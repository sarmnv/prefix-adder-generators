"""Generator registry and implementations."""

# Import analytical generators for side-effect registration.
import prefixgen.gen.analytical  # noqa: F401
from prefixgen.gen.front import AnalyticalFront, CompleteFront
from prefixgen.gen.registry import register

# Register front generators.
register(AnalyticalFront())
register(CompleteFront())
