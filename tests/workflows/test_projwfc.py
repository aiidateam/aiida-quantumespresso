"""Tests for projwfc restart and projected-bands workflows."""

from types import SimpleNamespace

import pytest
from aiida import orm
from aiida.common import AttributeDict
from aiida.engine.utils import instantiate_process
from aiida.manage.manager import get_manager

from aiida_quantumespresso.calculations.projwfc import ProjwfcCalculation
from aiida_quantumespresso.workflows.projwfc.bands import ProjwfcBandsWorkChain
from aiida_quantumespresso.workflows.projwfc.base import ProjwfcBaseWorkChain


def test_projection_builder_overrides(fixture_code):
    """Projection parameters and metadata overrides retain protocol defaults."""
    code = fixture_code('quantumespresso.projwfc')
    builder = ProjwfcBaseWorkChain.get_builder_from_protocol(
        code,
        overrides={
            'projwfc': {
                'parameters': {'PROJWFC': {'deltae': 0.05}},
                'metadata': {'options': {'withmpi': False}},
            }
        },
    )
    assert builder.projwfc.parameters.get_dict()['PROJWFC']['deltae'] == 0.05
    assert builder.projwfc.metadata.options['withmpi'] is False
    assert builder.projwfc.metadata.options['max_wallclock_seconds'] == 43200


@pytest.mark.parametrize(('legacy', 'current'), [('moderate', 'balanced'), ('precise', 'stringent')])
def test_projection_protocol_aliases(fixture_code, legacy, current):
    """Legacy protocol names resolve to the equivalent QE protocol."""
    code = fixture_code('quantumespresso.projwfc')
    old = ProjwfcBaseWorkChain.get_builder_from_protocol(code, protocol=legacy)
    new = ProjwfcBaseWorkChain.get_builder_from_protocol(code, protocol=current)
    assert old.projwfc.parameters.get_dict() == new.projwfc.parameters.get_dict()
    assert dict(old.projwfc.metadata.options) == dict(new.projwfc.metadata.options)


@pytest.mark.usefixtures('pseudo_family')
def test_projected_bands_builder_and_handoff(fixture_code, generate_structure, fixture_localhost, monkeypatch):
    """Preserve both stages' inputs and pass the bands remote folder to projwfc."""
    pw = fixture_code('quantumespresso.pw')
    projwfc = fixture_code('quantumespresso.projwfc')
    structure = generate_structure()
    builder = ProjwfcBandsWorkChain.get_builder_from_protocol(
        pw,
        projwfc,
        structure,
        protocol='balanced',
        overrides={'projwfc': {'projwfc': {'parameters': {'PROJWFC': {'deltae': 0.1}}}}},
        options={'withmpi': False},
    )
    assert builder.scf.pw.code == pw
    assert builder.bands.pw.code == pw
    assert builder.projwfc.projwfc.code == projwfc
    assert builder.projwfc.projwfc.parameters.get_dict()['PROJWFC']['deltae'] == 0.1
    assert builder.projwfc.projwfc.metadata.options['withmpi'] is False
    assert builder.projwfc.projwfc.metadata.options['max_wallclock_seconds'] == 43200

    process = instantiate_process(get_manager().get_runner(), builder)
    remote = orm.RemoteData(computer=fixture_localhost, remote_path='/tmp/bands')
    process.ctx.workchain_bands = SimpleNamespace(outputs=AttributeDict({'remote_folder': remote}))
    submitted = {}

    def submit(workchain, **inputs):
        submitted.update(workchain=workchain, inputs=inputs)
        return SimpleNamespace(process_label='ProjwfcBaseWorkChain', pk=1)

    monkeypatch.setattr(process, 'submit', submit)
    process.run_projwfc()
    assert submitted['workchain'] is ProjwfcBaseWorkChain
    assert submitted['inputs']['projwfc']['parent_folder'] is remote
    assert submitted['inputs']['clean_workdir'].value is False
    process.ctx.workchain_projwfc = SimpleNamespace(is_finished_ok=False, exit_status=311)
    assert process.inspect_projwfc().status == 404


@pytest.mark.parametrize(
    ('stderr', 'settings', 'processes', 'expected_processes', 'expected_cmdline', 'exit_status'),
    [
        ('Use pencil decomposition (-pd .true.)', {}, 4, 4, ['-pd', '.true.'], 0),
        ('Use pencil decomposition (-pd .true.)', {'cmdline': ['-pd', '.true.']}, 4, 4, ['-pd', '.true.'], 311),
        ('Detected 1 oom-kill event(s) in step', {'cmdline': ['-nk', '4']}, 4, 2, ['-nk', '2'], 0),
        ('Out Of Memory', {'cmdline': ['-nk', '1']}, 4, 2, ['-nk', '1'], 0),
        ('Out Of Memory', {'CMDLINE': ['-npools', '2']}, 2, 1, ['-npools', '1'], 0),
        ('Out Of Memory', {}, 1, 1, [], 311),
        ('Unexpected failure', {}, 4, 4, [], 311),
    ],
)
def test_incomplete_stdout_recovery(
    fixture_code, fixture_localhost, stderr, settings, processes, expected_processes, expected_cmdline, exit_status
):
    """Retry recoverable failures and return an error when recovery is exhausted."""
    builder = ProjwfcBaseWorkChain.get_builder_from_protocol(fixture_code('quantumespresso.projwfc'))
    builder.projwfc.parent_folder = orm.RemoteData(computer=fixture_localhost, remote_path='/tmp/parent')
    builder.projwfc.metadata.options['resources'] = {'num_machines': 1, 'num_mpiprocs_per_machine': processes}
    builder.projwfc.settings = orm.Dict(settings)
    process = instantiate_process(get_manager().get_runner(), builder)
    process.setup()
    calculation = SimpleNamespace(
        process_label='ProjwfcCalculation',
        pk=1,
        exit_status=ProjwfcCalculation.exit_codes.ERROR_OUTPUT_STDOUT_INCOMPLETE.status,
        exit_message='incomplete output',
        get_scheduler_stderr=lambda: stderr,
    )

    result = process.handle_output_stdout_incomplete(calculation)
    assert result.exit_code.status == exit_status
    assert process.ctx.inputs.metadata['options']['resources']['num_mpiprocs_per_machine'] == expected_processes
    updated = process.ctx.inputs.settings.get_dict()
    assert updated.get('CMDLINE', updated.get('cmdline', [])) == expected_cmdline
