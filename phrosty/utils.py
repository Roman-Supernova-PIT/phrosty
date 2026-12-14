__all__ = [ 'ImageLookupError', 'band_aliases', 'config_value_or_default', 'given_position', 'map_band',
            'managed_pool', 'rss_report' ]

import contextlib
import gc
from multiprocessing import Pool
import os
import pathlib
import resource
import sys
import tempfile

from astropy.coordinates import SkyCoord
import astropy.units as u
import nvtx
import yaml

from snappl.config import Config
from snappl.logger import SNLogger


class ImageLookupError( RuntimeError ):
    """An image named in an input CSV file could not be loaded from the image collection."""


_band_dict = {
                "F062": "F062",
                "F087": "F087",
                "F106": "F106",
                "F129": "F129",
                "F146": "F146",
                "F158": "F158",
                "F184": "F184",
                "F213": "F213",
                "R062": "F062",
                "Z087": "F087",
                "Y106": "F106",
                "J129": "F129",
                "W146": "F146",
                "H158": "F158",
                "K213": "F213",
            }


def map_band(band_input):
    """Maps the possible band inputs in two different
    formats for flexibility.
    """

    try:
        return _band_dict[band_input]
    except KeyError:
        raise ValueError(f'Unknown band {band_input}; must be one of {list(_band_dict)}.')


def band_aliases( band_input ):
    """Return every accepted spelling of a band, with band_input first.

    e.g. band_aliases('F106') -> ['F106', 'Y106']
         band_aliases('Y106') -> ['Y106', 'F106']

    Written by Claude Opus 5.5.

    """
    canonical = map_band( band_input )
    aliases = [ b for b, f in _band_dict.items() if f == canonical ]
    # Try the spelling the user actually wrote first
    aliases.sort( key=lambda b: b != band_input )
    return aliases


def config_value_or_default( config, key, default ):
    """Get a config setting, or a default with a warning if the config doesn't have it.

    Parameters
    ----------
      config: snappl.config.Config
        The config to read.

      key: str
        Full name of the setting, e.g. 'photometry.phrosty.sfft.nonlinear_threshold'.

      default: object
        The value to use if the setting is missing (or null).

    Returns
    -------
      object
        The setting's value, or default.

    """
    value = config.value( key, None )
    if value is None:
        SNLogger.warning( f"{key} is not in the config; using the default {default}" )
        return default
    return value


def given_position( ra, dec, diaobj ):
    """The position given by --ra/--dec, with a missing coordinate taken from the DiaObject.

    Parameters
    ----------
      ra: float or None
        Given RA in degrees.  If None, the DiaObject's RA is used.

      dec: float or None
        Given Dec in degrees.  If None, the DiaObject's Dec is used.

      diaobj: snappl.diaobject.DiaObject
        The object whose ra and dec (degrees) fill a missing coordinate.

    Returns
    -------
      astropy.coordinates.SkyCoord
        The given position.

    """
    given_ra = diaobj.ra if ra is None else ra
    given_dec = diaobj.dec if dec is None else dec
    return SkyCoord( ra=given_ra * u.deg, dec=given_dec * u.deg )


def rss_report():
    """Report this process's current and peak resident memory (RSS).

    Used for the mem_trace config option.  Unlike tracemalloc, this
    has no overhead and also counts memory allocated outside of
    Python's tracking (e.g. by FFT libraries).  Covers only this
    process, not any pool workers or GPU memory.

    Written by Claude Opus 5.5.

    Returns
    -------
      str
        e.g. "RSS 12.3 GB (peak 18.4 GB)".  Current RSS is read from
        /proc, so on systems without it (e.g. macOS) only the peak is
        reported.

    """
    # ru_maxrss is in kilobytes on Linux but bytes on macOS
    peak = resource.getrusage( resource.RUSAGE_SELF ).ru_maxrss
    peak_gb = peak / 2**30 if sys.platform == 'darwin' else peak / 2**20
    try:
        with open( '/proc/self/statm' ) as ifp:
            cur_gb = int( ifp.read().split()[1] ) * os.sysconf( 'SC_PAGE_SIZE' ) / 2**30
        return f"RSS {cur_gb:.2f} GB (peak {peak_gb:.2f} GB)"
    except OSError:
        return f"peak RSS {peak_gb:.2f} GB"


def _use_config_file( config_path ):
    """Pool initializer: make the config that managed_pool wrote this worker's default config."""
    Config.get( config_path, setdefault=True )


@contextlib.contextmanager
def managed_pool( nprocs, wait_label=None, wait_color=0xff8888 ):
    """Context manager for a multiprocessing Pool that cleans up deterministically.

    This function was written by Claude Opus 5.5.

    Parameters
    ----------
      nprocs : int
        Number of worker processes. If nprocs <= 1, no pool is created and
        None is yielded, so callers can use the same `with` statement for
        both serial and parallel runs.

      wait_label : str or None, default None
        If given, waiting for the workers to finish (close + join) is wrapped
        in an nvtx range with this name, and logged. Use it to profile how
        long the pool's outstanding work takes after you stop submitting.

      wait_color : int, default 0xff8888
        Color of the nvtx range.

    Yields
    ------
      multiprocessing.pool.Pool or None

    Notes
    -----
    Pool objects sit in reference cycles, so their pipes can stay open until
    the garbage collector happens to run. Over many pools this exhausts the
    file descriptor limit (256 by default on macOS). Collecting explicitly
    on exit prevents that.

    You do not need to call close() or join() inside the `with` block;
    leaving the block does it for you.

    Each worker starts with a copy of this process's snappl config,
    including changes made after the config file was read (such as
    command-line overrides).  With the spawn and forkserver start
    methods, workers don't inherit it, and they would otherwise read
    the config file again or have no config at all (#252).
    """

    # Serial mode: nothing to create or clean up
    if nprocs <= 1:
        yield None
        return

    # The whole config, as this process has it, written to a file each worker reads when it starts.
    config_dir = tempfile.TemporaryDirectory( prefix='phrosty_pool_config_' )
    config_path = pathlib.Path( config_dir.name ) / 'config.yaml'
    config_path.write_text( yaml.safe_dump( Config.get().value() ) )
    pool = Pool( nprocs, initializer=_use_config_file, initargs=( str( config_path ), ) )
    try:
        yield pool

    except BaseException:
        # The body failed; don't wait on queued work, just kill the workers
        pool.terminate()
        pool.join()
        raise

    else:
        # Normal exit: stop accepting work, then wait for outstanding tasks.
        # This wait is the part worth profiling.
        wait_ctx = ( nvtx.annotate( wait_label, color=wait_color )
                     if wait_label is not None else contextlib.nullcontext() )
        with wait_ctx:
            if wait_label is not None:
                SNLogger.info( f"Waiting for {wait_label} processes to finish..." )
            pool.close()
            pool.join()
            if wait_label is not None:
                SNLogger.info( f"...{wait_label} processes done." )

        # Tear down the pool's handler threads
        pool.terminate()

    finally:
        # Break reference cycles so the pool's pipes are actually closed now
        del pool
        gc.collect()
        config_dir.cleanup()
