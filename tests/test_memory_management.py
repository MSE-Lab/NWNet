from __future__ import annotations

import unittest
from unittest.mock import patch

from nwnet.core.memory import release_memory


class MemoryManagementTests(unittest.TestCase):
    def test_release_memory_collects_gc_and_trims_when_available(self) -> None:
        with (
            patch("nwnet.core.memory.gc.collect") as mocked_collect,
            patch("nwnet.core.memory._malloc_trim", return_value=True) as mocked_trim,
        ):
            self.assertTrue(release_memory())

        mocked_collect.assert_called_once_with()
        mocked_trim.assert_called_once_with()


if __name__ == "__main__":
    unittest.main()
