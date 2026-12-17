"""ChimeraX LocalSTA: light local subtomogram refinement from a STAR file and a tomogram."""

__version__ = "0.1.0"

try:
    from chimerax.core.toolshed import BundleAPI
except ImportError:          # imported outside ChimeraX (tests, command line)
    BundleAPI = object


class _LocalSTAAPI(BundleAPI):

    api_version = 1

    @staticmethod
    def register_command(bi, ci, logger):
        from . import cmd
        from chimerax.core.commands import register
        desc = cmd.localsta_desc
        if desc.synopsis is None:
            desc.synopsis = ci.synopsis
        register(ci.name, desc, cmd.localsta)


bundle_api = _LocalSTAAPI()
