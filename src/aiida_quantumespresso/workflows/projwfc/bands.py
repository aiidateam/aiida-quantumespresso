"""Workchain to compute a projected band structure with Quantum ESPRESSO."""

from aiida import orm
from aiida.common import AttributeDict
from aiida.engine import ToContext, if_

from aiida_quantumespresso.utils.mapping import prepare_process_inputs
from aiida_quantumespresso.workflows.projwfc.base import ProjwfcBaseWorkChain
from aiida_quantumespresso.workflows.protocols.utils import recursive_merge
from aiida_quantumespresso.workflows.pw.bands import PwBandsWorkChain


class ProjwfcBandsWorkChain(PwBandsWorkChain):
    """Run SCF and bands calculations followed by projections of the bands wavefunctions."""

    @classmethod
    def define(cls, spec):
        """Define the projected-bands workflow."""
        super().define(spec)
        spec.expose_inputs(
            ProjwfcBaseWorkChain,
            namespace='projwfc',
            exclude=('clean_workdir', 'projwfc.parent_folder'),
            namespace_options={'help': 'Inputs for the projwfc.x restart workchain.'},
        )
        spec.outline(
            cls.setup,
            if_(cls.should_run_seekpath)(
                cls.run_seekpath,
            ),
            cls.run_scf,
            cls.inspect_scf,
            cls.run_bands,
            cls.inspect_bands,
            cls.run_projwfc,
            cls.inspect_projwfc,
            cls.results,
        )
        spec.expose_outputs(ProjwfcBaseWorkChain, namespace='projwfc')
        spec.exit_code(
            404,
            'ERROR_SUB_PROCESS_FAILED_PROJWFC',
            message='The ProjwfcBaseWorkChain sub process failed',
        )

    @classmethod
    def get_protocol_filepath(cls):
        """Return the path to the projected-bands protocol."""
        from importlib_resources import files

        from ..protocols import projwfc

        return files(projwfc) / 'bands.yaml'

    @classmethod
    def get_builder_from_protocol(cls, pw_code, projwfc_code, structure, *, protocol=None, overrides=None, **kwargs):
        """Return a builder for the PW and projwfc codes, structure, protocol and optional overrides.

        Keyword arguments are forwarded to the PW bands protocol builder. Its ``options`` argument is also
        applied to the projwfc calculation.
        """
        inputs = cls.get_protocol_inputs(protocol, overrides)
        projwfc_overrides = inputs.pop('projwfc', None)
        bands = PwBandsWorkChain.get_builder_from_protocol(
            code=pw_code, structure=structure, protocol=protocol, overrides=inputs, **kwargs
        )
        projection = ProjwfcBaseWorkChain.get_builder_from_protocol(
            projwfc_code, protocol=protocol, overrides=projwfc_overrides
        )
        if kwargs.get('options'):
            projection.projwfc.metadata.options = recursive_merge(
                dict(projection.projwfc.metadata.options), kwargs['options']
            )
        projection.pop('clean_workdir', None)

        builder = cls.get_builder()
        builder._update(bands._inputs(prune=True))
        builder.projwfc = projection
        return builder

    def run_projwfc(self):
        """Run projwfc.x using the bands calculation's remote folder."""
        inputs = AttributeDict(self.exposed_inputs(ProjwfcBaseWorkChain, namespace='projwfc'))
        inputs.metadata.call_link_label = 'projwfc'
        inputs.clean_workdir = orm.Bool(False)
        inputs.projwfc.parent_folder = self.ctx.workchain_bands.outputs.remote_folder
        inputs = prepare_process_inputs(ProjwfcBaseWorkChain, inputs)
        running = self.submit(ProjwfcBaseWorkChain, **inputs)
        self.report(f'launching {running.process_label}<{running.pk}>')
        return ToContext(workchain_projwfc=running)

    def inspect_projwfc(self):
        """Check that the projection workchain succeeded."""
        workchain = self.ctx.workchain_projwfc
        if not workchain.is_finished_ok:
            self.report(f'ProjwfcBaseWorkChain failed with exit status {workchain.exit_status}')
            return self.exit_codes.ERROR_SUB_PROCESS_FAILED_PROJWFC
        return None

    def results(self):
        """Expose the band structure and projection outputs."""
        super().results()
        self.out_many(self.exposed_outputs(self.ctx.workchain_projwfc, ProjwfcBaseWorkChain, namespace='projwfc'))
