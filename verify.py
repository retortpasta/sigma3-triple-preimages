"""Verify the cubic divisor-sum minimum against two exact band enumerations.

Default: validate the published manifest, prove the target's inverse image, and
check both native programs against a direct divisor sieve on small ranges.
--full: compile and replay both programs, optionally on one round-robin shard.
--compare PRIMARY AUDIT: compare a complete pair of saved native result trees.
--write-manifest PRIMARY AUDIT: rebuild the CSVs from complete agreeing runs.
"""
import argparse
import bisect
import csv
import runpy
import subprocess
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
WIDTH = 60_000_000
TARGET = 6_806_892_590_103_792_184_352_269_913_088
SOLUTIONS = (17_983_498_722, 18_202_944_242, 18_896_550_805)
BAND_FIELDS = ("lower_root", "upper_root", "input_count", "repeated_digest_keys",
               "repeated_exact_values", "groups_at_least_three")
GROUP_FIELDS = ("value", "multiplicity", "positive_preimages")


def require(test, message):
    if not test:
        raise ValueError(message)


@dataclass(frozen=True)
class Native:
    lower: int
    upper: int
    inputs: int
    repeated: int
    groups: dict


@dataclass(frozen=True)
class Band:
    lower: int
    upper: int
    inputs: int
    digest_repeats: int
    exact_repeats: int
    triples: int


def planned_bands():
    left, right = 0, 1
    while right**3 <= TARGET:
        right *= 2
    while right-left > 1:
        mid = (left+right)//2
        if mid**3 <= TARGET:
            left = mid
        else:
            right = mid
    return [(lo, min(lo+WIDTH,right)) for lo in range(0,right,WIDTH)]


def parse_native(text, primary, pairs=False):
    lines = text.splitlines()
    require(bool(lines), "missing native report")
    final = lines[-1].split()
    fields = ("band","counted","pair_keys","candidate_keys","triple_groups") if primary else (
        "band","counted","pair_groups","reported_groups" if pairs else "triple_groups")
    require(len(final) == 2*len(fields)+1, f"incorrect trailer: {final}")
    require((final[0],*final[3::2]) == fields, f"trailer labels: {final}")
    lo, hi = map(int,final[1:3])
    inputs, repeated = map(int,(final[4],final[6]))
    groups = {}
    for line in lines[:-1]:
        label, value, *preimages = line.split()
        y = int(value)
        xs = tuple(map(int,preimages))
        require(label=="group" and lo**3<=y<hi**3 and y not in groups, line)
        require(xs==tuple(sorted(set(xs))) and len(xs)>=(2 if pairs else 3), line)
        require(all(0<x<hi for x in xs), line)
        groups[y]=xs
    require(int(final[-1])==len(groups), "incorrect reported group count")
    require(0<=repeated<=inputs//2 and inputs>=sum(map(len,groups.values())), "count range")
    return Native(lo,hi,inputs,repeated,groups)


def compare_native(bounds, primary, audit):
    lo, hi = bounds
    require((lo,hi)==(primary.lower,primary.upper)==(audit.lower,audit.upper),
            f"wrong coordinates at {bounds}")
    require(primary.inputs==audit.inputs, f"input total mismatch at {bounds}")
    require(primary.groups==audit.groups, f"unequal full inverse images at {bounds}")
    return Band(lo,hi,primary.inputs,primary.repeated,audit.repeated,len(audit.groups))


def compare_saved(primary_dir, audit_dir):
    ranges=planned_bands()
    filenames = {f"{lo:012}.txt" for lo,_ in ranges}
    for path in (primary_dir,audit_dir):
        require({p.name for p in path.glob("*.txt")}==filenames,
                f"incomplete or unexpected results in {path}")
    rows=[]
    groups={}
    for bounds in ranges:
        name=f"{bounds[0]:012}.txt"
        primary=parse_native((primary_dir/name).read_text(),True)
        audit=parse_native((audit_dir/name).read_text(),False)
        rows.append(compare_native(bounds,primary,audit))
        groups.update(audit.groups)
    return rows,groups


def write_tables(rows, groups):
    RESULTS.mkdir(exist_ok=True)
    with (RESULTS/"bands.csv").open("w",newline="") as f:
        writer=csv.writer(f,lineterminator="\n")
        writer.writerow(BAND_FIELDS)
        for r in rows:
            writer.writerow((r.lower,r.upper,r.inputs,r.digest_repeats,r.exact_repeats,r.triples))
    with (RESULTS/"groups.csv").open("w",newline="") as f:
        writer=csv.writer(f,lineterminator="\n")
        writer.writerow(GROUP_FIELDS)
        for y,xs in sorted(groups.items()):
            writer.writerow([y,len(xs)," ".join(map(str,xs))])


def read_tables():
    with (RESULTS/"bands.csv").open(newline="") as f:
        reader=csv.reader(f)
        require(tuple(next(reader))==BAND_FIELDS, "unknown band CSV columns")
        rows=[Band(*map(int,record)) for record in reader]
    with (RESULTS/"groups.csv").open(newline="") as f:
        reader=csv.reader(f)
        require(tuple(next(reader))==GROUP_FIELDS,"unknown group CSV columns")
        groups={}
        for value,n,inputs in reader:
            y=int(value)
            xs=tuple(map(int,inputs.split()))
            require(y not in groups and xs==tuple(sorted(set(xs))) and int(n)==len(xs),value)
            groups[y]=xs
    return rows,groups


def validate(rows,groups):
    ranges=planned_bands()
    require([(r.lower,r.upper) for r in rows]==ranges, "coverage gap or overlap")
    require(groups=={TARGET:SOLUTIONS}, "unexpected groups with at least three preimages")
    boundaries=[r.lower**3 for r in rows]
    counts=Counter()
    for y in groups:
        i=bisect.bisect_right(boundaries,y)-1
        require(0<=i<len(rows) and y<rows[i].upper**3,"group outside checked range")
        counts[i]+=1
    for i,r in enumerate(rows):
        require(min(r.inputs,r.exact_repeats,r.digest_repeats,r.triples)>=0, str(r))
        require(r.triples==counts[i] and r.triples<=r.exact_repeats<=r.inputs//2,str(r))
        require(r.digest_repeats<=r.inputs//2,str(r))
    print(f"{len(rows)} complete bands; {sum(r.inputs for r in rows):,} inputs; "
          f"{sum(r.exact_repeats for r in rows):,} repeated exact values; "
          f"{len(groups)} value(s) of multiplicity at least three.",flush=True)


def native_outputs(directory):
    binaries=[]
    for name in ("band","audit"):
        binary=Path(directory)/name
        subprocess.run(["c++","-std=c++17","-O3",str(ROOT/(name+".cpp")),"-o",str(binary)],
                       check=True)
        binaries.append(binary)
    return binaries


def run_band(exe,lo,hi,primary,pairs=False):
    options=["--pairs"] if pairs else []
    output=subprocess.check_output([str(exe),str(lo),str(hi),*options],text=True)
    return parse_native(output,primary,pairs)


def check_small(primary_exe,audit_exe):
    limit=320_000
    sums=[0]*limit
    for d in range(1,limit):
        term=d**3
        for n in range(d,limit,d):
            sums[n]+=term
    for lo,hi in [(0,1),(0,2),(1,3),(2,37),(20,36),(37,1250),
                  (30_000,100_000),(0,250_000),(150_000,320_000)]:
        lower,upper=lo**3,hi**3
        chosen=[(n,sums[n]) for n in range(1,hi) if lower<=sums[n]<upper]
        freq=Counter(y for _,y in chosen)
        duplicate={y:[] for y,n in freq.items() if n>=2}
        for x,y in chosen:
            if y in duplicate:
                duplicate[y].append(x)
        duplicate={y:tuple(xs) for y,xs in duplicate.items()}
        a=run_band(audit_exe,lo,hi,False,True)
        p=run_band(primary_exe,lo,hi,True)
        require(a.inputs==p.inputs==len(chosen) and a.groups==duplicate, f"small {lo,hi}")
        require(p.groups=={y:xs for y,xs in duplicate.items() if len(xs)>=3}, str((lo,hi)))
        require(a.repeated==p.repeated==len(duplicate), str((lo,hi)))
    print("Both C++ implementations matched the elementary divisor-addition sieve.",flush=True)


def run_shard(rows, groups, shard, shards, programs):
    selected=list(range(shard,len(rows),shards))
    require(selected, "empty shard")
    for i in selected:
        r=rows[i]
        bounds=(r.lower,r.upper)
        p=run_band(programs[0],*bounds,True)
        a=run_band(programs[1],*bounds,False)
        require(compare_native(bounds,p,a)==r,f"published counts differ in band {i}")
        expected={y:xs for y,xs in groups.items() if r.lower**3<=y<r.upper**3}
        require(a.groups==expected,f"published inverse images differ in band {i}")
        print(f"Band {i}: [{r.lower}^3, {r.upper}^3), {r.inputs:,} inputs passed.",flush=True)
    print(f"Shard {shard}/{shards}: reproduced {len(selected)} bands with both programs.")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument("--full",action="store_true")
    mode.add_argument("--compare",nargs=2,type=Path,metavar=("PRIMARY","AUDIT"))
    mode.add_argument("--write-manifest",nargs=2,type=Path,metavar=("PRIMARY","AUDIT"))
    parser.add_argument("--shard",type=int,default=0)
    parser.add_argument("--shards",type=int,default=1)
    args=parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable Python assertions")
    if not 0<=args.shard<args.shards<=len(planned_bands()):
        parser.error("shard must be between 0 and shards-1; shards cannot exceed the band count")
    if (args.shard or args.shards!=1) and not args.full:
        parser.error("sharding requires --full")
    if args.write_manifest:
        rows,groups=compare_saved(*args.write_manifest)
        validate(rows,groups)
        write_tables(rows,groups)
        return
    rows,groups=read_tables()
    validate(rows,groups)
    if args.compare:
        matched=compare_saved(*args.compare)
        require(matched==(rows,groups),"manifests differ")
        print("Every saved primary and audit band matches the committed manifest.")
        return
    with TemporaryDirectory() as tmp:
        binaries=native_outputs(tmp)
        if args.full:
            run_shard(rows,groups,args.shard,args.shards,binaries)
        else:
            assert runpy.run_path(str(ROOT/"inverse.py"))["verify"]()==list(SOLUTIONS)
            check_small(*binaries)


if __name__=="__main__":
    main()

