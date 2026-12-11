"""Run and validate disjoint cube-root bands up to the constructed upper bound."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
import subprocess

UPPER = 6_806_892_590_103_792_184_352_269_913_088
WIDTH = 60_000_000

def last_root():
    lo, hi = 1, 30_000_000_000
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**3 <= UPPER:
            lo = mid
        else:
            hi = mid
    return hi

def bands():
    end = last_root()
    return [(a,min(a+WIDTH,end)) for a in range(0,end,WIDTH)]

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--workers',type=int,default=1)
    parser.add_argument('--shards',type=int,default=1)
    parser.add_argument('--shard',type=int,default=0)
    args = parser.parse_args()
    if args.workers < 1 or not (0 <= args.shard < args.shards):
        parser.error('invalid shard or worker count')
    args.output.mkdir(exist_ok=True,parents=True)
    command = str(args.executable.resolve())
    parts = bands()[args.shard::args.shards]
    def run(part):
        a,b = part
        result = subprocess.check_output([command,str(a),str(b)],text=True)
        lines = result.strip().splitlines()
        final = lines[-1].split()
        if final[:3] != ['band',str(a),str(b)] or int(final[-1]) != len(lines)-1:
            raise ValueError(result)
        path = args.output / f'{a:012d}.txt'
        path.write_text(result)
        return result
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for result in pool.map(run,parts):
            print(result,end='',flush=True)

if __name__ == '__main__':
    main()
