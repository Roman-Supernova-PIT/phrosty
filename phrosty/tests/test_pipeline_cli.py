"""Tests of the phrosty command line when the config is missing or incomplete.

These run ``pipeline.py`` in a subprocess, because ``conftest.py`` sets a
global config for the test session, and the point here is what happens
without one.

This was Claude Opus 5.5's idea in light of issue #76.
It was a good idea. Approved by LNA.

"""

import os
import pathlib
import subprocess
import sys

import pytest

from phrosty.pipeline import _config_problem

_direc = pathlib.Path( __file__ ).parent.resolve()
_pipeline = _direc.parent / 'pipeline.py'
_test_config = _direc / 'phrosty_test_config.yaml'


def _run( args, **env_changes ):
    """Run pipeline.py with SNPIT_CONFIG and SNPIT_DEFAULT_CONFIG removed, then env_changes applied."""
    env = { k: v for k, v in os.environ.items() if k not in ( 'SNPIT_CONFIG', 'SNPIT_DEFAULT_CONFIG' ) }
    env.update( env_changes )
    return subprocess.run( [ sys.executable, str( _pipeline ), *args ],
                           env=env, capture_output=True, text=True, timeout=300 )


def test_help_without_config():
    res = _run( [ '--help' ] )
    assert res.returncode == 0, res.stderr
    assert '--oid' in res.stdout
    assert '--science-images' in res.stdout
    assert 'Options set in the config file are not shown' in res.stdout
    assert 'SNPIT_CONFIG is not set' in res.stdout


def test_short_help_without_config():
    res = _run( [ '-h' ] )
    assert res.returncode == 0, res.stderr
    assert '--oid' in res.stdout


@pytest.fixture
def config_needing_default( tmp_path ):
    """A config that, like phrosty_config_default.yaml, must preload ${SNPIT_DEFAULT_CONFIG}."""
    path = tmp_path / 'needs_default_config.yaml'
    path.write_text( "preloads:\n  - ${SNPIT_DEFAULT_CONFIG}\n" )
    return path


def test_help_without_default_config( config_needing_default ):
    res = _run( [ '--help' ], SNPIT_CONFIG=str( config_needing_default ) )
    assert res.returncode == 0, res.stderr
    assert '--oid' in res.stdout
    assert '${SNPIT_DEFAULT_CONFIG}' in res.stdout


def test_help_with_config():
    if 'SNPIT_DEFAULT_CONFIG' not in os.environ:
        pytest.skip( "SNPIT_DEFAULT_CONFIG is not set" )
    res = _run( [ '--help' ], SNPIT_CONFIG=str( _test_config ),
                SNPIT_DEFAULT_CONFIG=os.environ['SNPIT_DEFAULT_CONFIG'] )
    assert res.returncode == 0, res.stderr
    assert '--oid' in res.stdout
    assert '--photometry-phrosty-nprocs' in res.stdout
    assert 'not shown' not in res.stdout


def test_run_without_config_fails_with_message():
    res = _run( [ '--oid', '1', '-b', 'Y106' ] )
    assert res.returncode == 1
    assert 'SNPIT_CONFIG is not set' in res.stderr
    assert 'Traceback' not in res.stderr


def test_run_without_default_config_fails_with_message( config_needing_default ):
    res = _run( [ '--oid', '1', '-b', 'Y106' ], SNPIT_CONFIG=str( config_needing_default ) )
    assert res.returncode == 1
    assert 'Error, could not read the phrosty configuration' in res.stderr
    assert '${SNPIT_DEFAULT_CONFIG}' in res.stderr


def test_config_problem():
    assert 'SNPIT_CONFIG' in _config_problem(
        RuntimeError( 'No default config defined yet; run Config.init(configfile)' ) )
    assert _config_problem( RuntimeError( 'Failed to find substitution in ${FOO}' ) ).endswith( '${FOO}' )
    assert _config_problem( ValueError( 'something else' ) ) is None
