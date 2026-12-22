"""ChimeraX LocalSTA: light local subtomogram refinement from a STAR file and a tomogram."""

__version__ = "0.8.3"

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

    @staticmethod
    def start_tool(session, bi, ti):
        from .tool import LocalSTATool
        return LocalSTATool(session, ti.name)


bundle_api = _LocalSTAAPI()
