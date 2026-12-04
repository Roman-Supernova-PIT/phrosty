import pytest

from phrosty.pipeline import sfft_kwargs_from_config

_FIELD = 'photometry.phrosty.sfft.sfft_kwargs'


@pytest.fixture
def set_sfft_kwargs( config ):
    """Set photometry.phrosty.sfft.sfft_kwargs for one test, then restore it."""
    had_field = config.value( _FIELD, None ) is not None
    original = config.value( _FIELD, None )

    def _set( value ):
        config._static = False
        try:
            config.set_value( _FIELD, value )
        finally:
            config._static = True

    yield _set

    config._static = False
    try:
        if had_field:
            config.set_value( _FIELD, original )
        else:
            config.delete_field( _FIELD, missing_ok=True )
    finally:
        config._static = True


def test_sfft_kwargs_missing_is_empty( config, set_sfft_kwargs ):
    set_sfft_kwargs( None )
    assert sfft_kwargs_from_config() == {}


def test_sfft_kwargs_empty_dict( config, set_sfft_kwargs ):
    set_sfft_kwargs( {} )
    assert sfft_kwargs_from_config() == {}


def test_sfft_kwargs_passed_through( config, set_sfft_kwargs ):
    set_sfft_kwargs( { 'GKerHW': 2, 'BGPolyOrder': 1 } )
    assert sfft_kwargs_from_config() == { 'GKerHW': 2, 'BGPolyOrder': 1 }


def test_sfft_kwargs_not_a_dict( config, set_sfft_kwargs ):
    set_sfft_kwargs( 2 )
    with pytest.raises( TypeError, match='must be a dictionary' ):
        sfft_kwargs_from_config()


@pytest.mark.parametrize( 'key', [ 'KerPolyOrder', 'BACKEND_4SUBTRACT', 'PixA_target', 'hdr_object' ] )
def test_sfft_kwargs_reserved_key( config, set_sfft_kwargs, key ):
    set_sfft_kwargs( { 'GKerHW': 2, key: 1 } )
    with pytest.raises( ValueError, match=key ):
        sfft_kwargs_from_config()
