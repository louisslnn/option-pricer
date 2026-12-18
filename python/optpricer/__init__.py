"""Option pricing library: C++17 engine with Python bindings."""

from ._core import *  # noqa: F401,F403  (re-export everything defined in bindings.cpp)
from ._core import __version__  # noqa: F401