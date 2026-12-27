"""Exact check of REGULAR.md. Standard library and C++17 with assertions enabled."""
import os
from pathlib import Path
import subprocess
import tempfile


def main():
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        for part in ["groups", "small", "eight"]:
            src = Path(__file__).with_name("regular_" + part + ".cpp").resolve()
            exe = tmp / part
            subprocess.run([os.environ.get("CXX", "c++"), "-O3", "-std=c++17",
                            str(src), "-o", str(exe)], check=True)
            print(part, flush=True)
            if part == "small":
                with (tmp / "groupcases").open("r") as data:
                    subprocess.run([str(exe)], cwd=tmp, stdin=data, check=True)
            else:
                subprocess.run([str(exe)], cwd=tmp, check=True)

if __name__ == "__main__":
    main()
