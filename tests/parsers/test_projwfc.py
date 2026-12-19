"""Tests for the `ProjwfcParser`."""

import pytest


@pytest.fixture
def generate_projwfc_node(generate_calc_job_node, fixture_localhost, tmpdir):
    """Fixture to constructure a ``projwfc.x`` calcjob node for a specified test."""

    def _generate_projwfc_node(test_name):
        """Generate a mock ``ProjwfcCalculation`` node for testing the parsing.

        :param test_name: The name of the test folder that contains the output files.
        """
        entry_point_calc_job = 'quantumespresso.projwfc'

        retrieve_temporary_list = ['data-file-schema.xml', '*.pdos*', '*.ldos_boxes']
        attributes = {'retrieve_temporary_list': retrieve_temporary_list}

        return generate_calc_job_node(
            entry_point_name=entry_point_calc_job,
            computer=fixture_localhost,
            test_name=test_name,
            attributes=attributes,
            retrieve_temporary=(tmpdir, retrieve_temporary_list),
        )

    return _generate_projwfc_node


@pytest.mark.parametrize('test_name', ['nonpolarised', 'noncollinear', 'spinorbit', 'numbered_kinds'])
def test_projwfc(generate_projwfc_node, generate_parser, data_regression, tmpdir, test_name):
    """Test `ProjwfcParser` for various spin types."""
    node = generate_projwfc_node(test_name)
    parser = generate_parser('quantumespresso.projwfc')
    results, calcfunction = parser.parse_from_node(node, store_provenance=False, retrieved_temporary_folder=tmpdir)

    assert calcfunction.is_finished, calcfunction.exception
    assert calcfunction.is_finished_ok, calcfunction.exit_message

    for link_name in ['output_parameters', 'Dos', 'Pdos', 'bands', 'projections']:
        assert link_name in results, list(results.keys())

    data_regression.check(
        {
            'Dos': results['Dos'].base.attributes.all,
            'Pdos': results['Pdos'].base.attributes.all,
            'bands': results['bands'].base.attributes.all,
            'bands_values': results['bands'].get_array('bands')[:, :5].tolist(),
            'projections': {
                k: v
                for k, v in results['projections'].base.attributes.all.items()
                if k not in ['reference_bandsdata_uuid']
            },
        }
    )


def test_projwfc_spinpolarised(generate_projwfc_node, generate_parser, data_regression, tmpdir):
    """Test ``ProjwfcParser`` on the results of a spin-polarised ``projwfc.x`` calculation."""
    node = generate_projwfc_node('spinpolarised')
    parser = generate_parser('quantumespresso.projwfc')
    results, calcfunction = parser.parse_from_node(node, store_provenance=False, retrieved_temporary_folder=tmpdir)

    assert calcfunction.is_finished, calcfunction.exception
    assert calcfunction.is_finished_ok, calcfunction.exit_message

    for link_name in [
        'output_parameters',
        'Dos',
        'Pdos',
        'bands_up',
        'bands_down',
        'projections_up',
        'projections_down',
    ]:
        assert link_name in results, list(results.keys())

    data_regression.check(
        {
            'Dos': {
                array_name: results['Dos'].get_array(array_name).tolist()
                for array_name in results['Dos'].get_arraynames()
            },
            'Pdos': {
                array_name: results['Pdos'].get_array(array_name).tolist()
                for array_name in results['Pdos'].get_arraynames()
            },
            'bands_up': results['bands_up'].base.attributes.all,
            'bands_down': results['bands_down'].base.attributes.all,
            'projections_up': {
                k: v
                for k, v in results['projections_up'].base.attributes.all.items()
                if k not in ['reference_bandsdata_uuid']
            },
            'projections_down': {
                k: v
                for k, v in results['projections_down'].base.attributes.all.items()
                if k not in ['reference_bandsdata_uuid']
            },
        }
    )


@pytest.mark.parametrize('test_name', ['tdosinboxes', 'tdosinboxes_polarized', 'tdosinboxes_noncollinear'])
def test_projwfc_tdosinboxes(generate_projwfc_node, generate_parser, data_regression, tmpdir, test_name):
    """Test ``ProjwfcParser`` on the results of a ``projwfc.x`` calculation with tdosinboxes for LDOS calculation."""
    node = generate_projwfc_node(test_name)
    parser = generate_parser('quantumespresso.projwfc')
    results, calcfunction = parser.parse_from_node(node, store_provenance=False, retrieved_temporary_folder=tmpdir)

    assert calcfunction.is_finished, calcfunction.exception
    assert calcfunction.is_finished_ok, calcfunction.exit_message

    for link_name in ['output_parameters', 'Dos', 'Pdos', 'Ldos']:
        assert link_name in results, list(results.keys())

    data_regression.check(
        {
            'Dos': results['Dos'].base.attributes.all,
            'Pdos': results['Pdos'].base.attributes.all,
            'Ldos': results['Ldos'].base.attributes.all,
        }
    )


@pytest.mark.parametrize('test_name', ['kresolveddos', 'kresolveddos_ldos'])
def test_projwfc_kresolveddos(generate_projwfc_node, generate_parser, data_regression, tmpdir, test_name):
    """Test ``ProjwfcParser`` on the results of a non-polarised ``projwfc.x`` calculation."""
    node = generate_projwfc_node(test_name)
    parser = generate_parser('quantumespresso.projwfc')
    results, calcfunction = parser.parse_from_node(node, store_provenance=False, retrieved_temporary_folder=tmpdir)

    assert calcfunction.is_finished, calcfunction.exception
    assert calcfunction.is_finished_ok, calcfunction.exit_message

    if test_name == 'kresolveddos':
        link_names = ['output_parameters', 'Dos', 'Pdos', 'bands', 'projections']
    else:
        link_names = ['output_parameters', 'Dos', 'Pdos', 'Ldos']

    for link_name in link_names:
        assert link_name in results, list(results.keys())

    if test_name == 'kresolveddos':
        data_regression.check(
            {
                'Dos': results['Dos'].base.attributes.all,
                'Dos_arrays': {
                    array_name: results['Dos'].get_array(array_name)[:2, :3].tolist()
                    for array_name in results['Dos'].get_arraynames()
                },
                'Pdos': results['Pdos'].base.attributes.all,
                'Pdos_arrays': {
                    array_name: results['Pdos'].get_array(array_name)[:2, :3].tolist()
                    for array_name in results['Pdos'].get_arraynames()
                },
                'bands': results['bands'].base.attributes.all,
                'projections': {
                    k: v
                    for k, v in results['projections'].base.attributes.all.items()
                    if k not in ['reference_bandsdata_uuid']
                },
                'projections_arrays': {
                    array_name: results['projections'].get_array(array_name)[:2, :3].tolist()
                    for array_name in results['projections'].get_arraynames()
                },
            }
        )
    else:
        data_regression.check(
            {
                'Dos': results['Dos'].base.attributes.all,
                'Dos_arrays': {
                    array_name: results['Dos'].get_array(array_name)[:2, :3].tolist()
                    for array_name in results['Dos'].get_arraynames()
                },
                'Pdos': results['Pdos'].base.attributes.all,
                'Pdos_arrays': {
                    array_name: results['Pdos'].get_array(array_name)[:2, :3].tolist()
                    for array_name in results['Pdos'].get_arraynames()
                },
                'Ldos': results['Ldos'].base.attributes.all,
                'Ldos_arrays': {
                    array_name: results['Ldos'].get_array(array_name)[:2, :3].tolist()
                    for array_name in results['Ldos'].get_arraynames()
                },
            }
        )


def test_projwfc_no_retrieved_temporary(generate_calc_job_node, fixture_localhost, generate_parser):
    """Test ``ProjwfcParser`` fails when the retrieved temporary folder is missing."""
    node = generate_calc_job_node(
        entry_point_name='quantumespresso.projwfc',
        computer=fixture_localhost,
        test_name='xml_missing',
    )
    parser = generate_parser('quantumespresso.projwfc')
    _, calcfunction = parser.parse_from_node(node, store_provenance=False)

    assert calcfunction.is_failed, calcfunction.process_state
    assert calcfunction.exit_status == node.process_class.exit_codes.ERROR_NO_RETRIEVED_TEMPORARY_FOLDER.status


@pytest.mark.parametrize(
    ('test_name', 'exit_status'),
    [
        ('xml_missing', 303),
        ('xml_parse', 321),
        ('xml_format', 322),
    ],
)
def test_projwfc_xml_failures(generate_projwfc_node, generate_parser, tmpdir, test_name, exit_status):
    """Test ``ProjwfcParser`` fails when the XML is missing."""
    node = generate_projwfc_node(test_name)
    parser = generate_parser('quantumespresso.projwfc')
    _, calcfunction = parser.parse_from_node(node, store_provenance=False, retrieved_temporary_folder=tmpdir)

    assert calcfunction.is_failed, calcfunction.process_state
    assert calcfunction.exit_status == exit_status


def test_projwfc_missing_pdos_tot(generate_projwfc_node, generate_parser, tmpdir):
    """Test ``ProjwfcParser`` returns ``ERROR_MISSING_PDOSTOT_FILE`` when ``*pdos_tot*`` is absent."""
    node = generate_projwfc_node('nonpolarised')
    for path in tmpdir.listdir('*pdos_tot*'):
        path.remove()

    parser = generate_parser('quantumespresso.projwfc')
    _, calcfunction = parser.parse_from_node(node, store_provenance=False, retrieved_temporary_folder=tmpdir)

    assert calcfunction.is_failed, calcfunction.process_state
    assert calcfunction.exit_status == node.process_class.exit_codes.ERROR_MISSING_PDOSTOT_FILE.status


def test_projwfc_unreadable_pdos_tot(generate_projwfc_node, generate_parser, tmpdir):
    """Test ``ProjwfcParser`` returns ``ERROR_READING_PDOSTOT_FILE`` when ``*pdos_tot*`` cannot be read."""
    node = generate_projwfc_node('nonpolarised')
    for path in tmpdir.listdir('*pdos_tot*'):
        path.remove()
        path.mkdir()

    parser = generate_parser('quantumespresso.projwfc')
    _, calcfunction = parser.parse_from_node(node, store_provenance=False, retrieved_temporary_folder=tmpdir)

    assert calcfunction.is_failed, calcfunction.process_state
    assert calcfunction.exit_status == node.process_class.exit_codes.ERROR_READING_PDOSTOT_FILE.status


def test_projwfc_missing_ldos_boxes(generate_projwfc_node, generate_parser, tmpdir):
    """Test ``ProjwfcParser`` returns ``ERROR_MISSING_LDOSBOXES_FILE`` when ``*ldos_boxes*`` is absent."""
    node = generate_projwfc_node('tdosinboxes')
    for path in tmpdir.listdir('*ldos_boxes*'):
        path.remove()

    parser = generate_parser('quantumespresso.projwfc')
    _, calcfunction = parser.parse_from_node(node, store_provenance=False, retrieved_temporary_folder=tmpdir)

    assert calcfunction.is_failed, calcfunction.process_state
    assert calcfunction.exit_status == node.process_class.exit_codes.ERROR_MISSING_LDOSBOXES_FILE.status


def test_projwfc_unreadable_ldos_boxes(generate_projwfc_node, generate_parser, tmpdir):
    """Test ``ProjwfcParser`` returns ``ERROR_READING_LDOSBOXES_FILE`` when ``*ldos_boxes*`` cannot be read."""
    node = generate_projwfc_node('tdosinboxes')
    for path in tmpdir.listdir('*ldos_boxes*'):
        path.remove()
        path.mkdir()

    parser = generate_parser('quantumespresso.projwfc')
    _, calcfunction = parser.parse_from_node(node, store_provenance=False, retrieved_temporary_folder=tmpdir)

    assert calcfunction.is_failed, calcfunction.process_state
    assert calcfunction.exit_status == node.process_class.exit_codes.ERROR_READING_LDOSBOXES_FILE.status
