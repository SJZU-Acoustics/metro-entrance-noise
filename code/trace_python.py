"""Record data reads, including library calls via io.open and zipfile."""
from pathlib import Path
import os
import runpy
import sys

root = Path.cwd().resolve()

def trace(event, args):
    if event != 'open':
        return
    file, mode, flags = args
    if not isinstance(file, str) or not file.endswith(('.csv', '.xlsx')):
        return
    if (flags & os.O_ACCMODE) == os.O_WRONLY:
        return
    path = Path(file).resolve()
    with (root/'verification/input_reads.txt').open('a') as log:
        print(path.relative_to(root) if path.is_relative_to(root) else path, file=log)

sys.addaudithook(trace)
runpy.run_path(sys.argv[1], run_name='__main__')
