import os
from pathlib import Path

import pytest


@pytest.fixture
def legacy_reference():
    directory = os.environ.get("GO_BUILDER_TEST_LEGACY_REFERENCE")
    if directory is None:
        pytest.skip("Set GO_BUILDER_TEST_LEGACY_REFERENCE for the archived OFF library")
    return Path(directory)
