#!/usr/bin/env python3
"""Self-test of check_cu_ntiedtke.py in the test_*.py sweep (run: python test_check_cu_ntiedtke.py).

The checker carries its own self-test, every comparison on synthetic runs, logs and ledgers that should pass and
that should fail (check_cu_ntiedtke.py --self-test); this runs it and fails when it fails.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_cu_ntiedtke  # noqa: E402


def test_checker_self_test():
    assert check_cu_ntiedtke.self_test() == 0, "check_cu_ntiedtke.py --self-test failed"


if __name__ == "__main__":
    tests = [value for name, value in sorted(globals().items()) if name.startswith("test_")]
    for test in tests:
        test()
        print(f"PASS {test.__name__}")
    print(f"test_check_cu_ntiedtke: {len(tests)} of {len(tests)} tests passed")
