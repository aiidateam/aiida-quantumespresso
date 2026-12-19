"""Restart workflow for Quantum ESPRESSO projwfc.x."""

import re

from aiida import orm
from aiida.common import AttributeDict
from aiida.common.lang import type_check
from aiida.engine import BaseRestartWorkChain, ProcessHandlerReport, process_handler, while_

from aiida_quantumespresso.calculations.projwfc import ProjwfcCalculation
from aiida_quantumespresso.workflows.protocols.utils import ProtocolMixin


class ProjwfcBaseWorkChain(ProtocolMixin, BaseRestartWorkChain):
    """Run projwfc.x with recovery for incomplete output caused by resource limitations."""

    _process_class = ProjwfcCalculation

    @classmethod
    def define(cls, spec):
        """Define inputs, outputs, and the restart loop."""
        super().define(spec)
        spec.expose_inputs(ProjwfcCalculation, namespace='projwfc')
        spec.input(
            'projwfc.metadata.options.resources',
            valid_type=dict,
            default={'num_machines': 1, 'num_mpiprocs_per_machine': 1},
            required=False,
        )
        spec.expose_outputs(ProjwfcCalculation)
        spec.outline(
            cls.setup,
            while_(cls.should_run_process)(
                cls.run_process,
                cls.inspect_process,
            ),
            cls.results,
        )
        spec.exit_code(
            311,
            'ERROR_OUTPUT_STDOUT_INCOMPLETE',
            message='The stdout output file was incomplete probably because the calculation got interrupted.',
        )

    @classmethod
    def get_protocol_filepath(cls):
        """Return the path to the projwfc protocol."""
        from importlib_resources import files

        from ..protocols import projwfc

        return files(projwfc) / 'base.yaml'

    @classmethod
    def get_builder_from_protocol(cls, code, *, protocol=None, overrides=None):
        """Return a builder for a projwfc code and protocol, with optional input overrides."""
        if isinstance(code, (int, str)):
            code = orm.load_code(code)
        type_check(code, orm.Code)

        inputs = cls.get_protocol_inputs(protocol, overrides)
        projection = inputs['projwfc']
        builder = cls.get_builder()
        builder.projwfc.code = code
        builder.projwfc.parameters = orm.Dict(projection['parameters'])
        builder.projwfc.metadata = projection['metadata']
        if 'settings' in projection:
            builder.projwfc.settings = orm.Dict(projection['settings'])
        builder.clean_workdir = orm.Bool(inputs['clean_workdir'])
        return builder

    def setup(self):
        """Initialize the calculation inputs for the restart loop."""
        super().setup()
        self.ctx.inputs = AttributeDict(self.exposed_inputs(ProjwfcCalculation, 'projwfc'))

    def report_error_handled(self, calculation, action):
        """Report a failed calculation and the action taken."""
        self.report(
            f'{calculation.process_label}<{calculation.pk}> failed with exit status '
            f'{calculation.exit_status}: {calculation.exit_message}'
        )
        self.report(f'Action taken: {action}')

    @process_handler(exit_codes=[ProjwfcCalculation.exit_codes.ERROR_OUTPUT_STDOUT_INCOMPLETE])
    def handle_output_stdout_incomplete(self, calculation):
        """Retry with pencil decomposition or fewer MPI processes when appropriate."""
        stderr = calculation.get_scheduler_stderr() or ''
        settings = self.ctx.inputs.get('settings')
        settings_dict = settings.get_dict() if isinstance(settings, orm.Dict) else dict(settings or {})
        cmdline_key = 'CMDLINE' if 'CMDLINE' in settings_dict else 'cmdline'
        cmdline = list(settings_dict.get(cmdline_key, []))

        if 'Use pencil decomposition (-pd .true.)' in stderr:
            if '-pd' in cmdline:
                self.report_error_handled(calculation, 'Pencil decomposition is already enabled')
                return ProcessHandlerReport(True, self.exit_codes.ERROR_OUTPUT_STDOUT_INCOMPLETE)
            cmdline.extend(['-pd', '.true.'])
            settings_dict[cmdline_key] = cmdline
            self.ctx.inputs.settings = orm.Dict(settings_dict)
            self.report_error_handled(calculation, 'Enabled pencil decomposition (-pd .true.)')
            return ProcessHandlerReport(True)

        if not re.search(r'Detected \d+ oom-kill event\(s\) in step|Out Of Memory', stderr):
            self.report_error_handled(calculation, 'Unrecoverable incomplete stdout error')
            return ProcessHandlerReport(True, self.exit_codes.ERROR_OUTPUT_STDOUT_INCOMPLETE)

        resources = self.ctx.inputs.metadata['options']['resources']
        current = resources.get('num_mpiprocs_per_machine', 1)
        if current <= 1:
            self.report_error_handled(calculation, 'Out of memory with one MPI process per machine')
            return ProcessHandlerReport(True, self.exit_codes.ERROR_OUTPUT_STDOUT_INCOMPLETE)

        resources['num_mpiprocs_per_machine'] = current // 2
        for key in ('-nk', '-npools'):
            if key in cmdline:
                index = cmdline.index(key)
                if index + 1 < len(cmdline):
                    try:
                        cmdline[index + 1] = str(max(1, int(cmdline[index + 1]) // 2))
                    except ValueError:
                        self.report(f'Cannot reduce non-integer {key} value {cmdline[index + 1]!r}')
        if settings is not None:
            settings_dict[cmdline_key] = cmdline
            self.ctx.inputs.settings = orm.Dict(settings_dict)
        self.report_error_handled(calculation, f'Reduced MPI processes per machine from {current} to {current // 2}')
        return ProcessHandlerReport(True)
