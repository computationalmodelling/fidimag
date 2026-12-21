import platform

try:
    from . import extensions
    from . import atomistic
    from . import micro
    from . import common
    citation = common.citation
except ImportError as e:
    message = """
    Could not load the Fidimag extensions: {}

      1) If they are not built, run `uv sync` from the root directory of the
         repository. See BUILD.md for the details.

      2) Fidimag needs SUNDIALS 7.6.0 and FFTW 3. The scripts
         `install-sundials.sh` and `install-fftw.sh` in the folder `bin`
         install them in the folder `local`.

      3) If the libraries are installed but not found, add their folder to
         LD_LIBRARY_PATH:
         export LD_LIBRARY_PATH=/path/to/fidimag/local/lib:$LD_LIBRARY_PATH

      4) If it still does not work, please create an issue, with this message,
         on https://github.com/computationalmodelling/fidimag/issues

         Architecture: {}
         Platform: {}
    """
    raise ImportError(message.format(e, platform.machine(), platform.platform())) from e


__version__ = '4.0'
