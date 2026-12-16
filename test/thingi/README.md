# thingi e2e

End-to-end check on Thingi10K models at gridscale 0.02 with the smoothest field.
The models are `~/dev/models/thingi/<id>.obj`, and `~/dev/models/thingi/list.txt` lists their paths.

## Result (2026-12-02)

| run | list | ok / possible |
|---|---|---|
| main 7932da9 | first 3320 of list.txt | 1469 ok, 715 ccw failures (`main_3320.txt`) |
| this branch | `all.txt` (1008) | 919 / 949, 96.8% (`s6_e2e.txt`) |

- `all.txt`: main's ccw failures (715) plus every 5th main success in id order (293).
- `impossible.txt`: the 59 models whose field admits no quad mesh. A model is impossible when it has
  a cone of index >= 4, or when chi = 0 and the cones are exactly one +1 and one -1 (`all_sing.txt`).
- "possible" = `all.txt` minus `impossible.txt` = 949.

Use `all.txt` and `s6_e2e.txt` as the fixed baseline. Don't regenerate the list: a different main
result shifts the every-5th sample and changes the score. The 920/949 run of 2026-11-26 used a list
sampled from another main run, so its 1-model difference comes from the sample, not from the code.

## Reproduce

Build `test_remesh` and `singhist` from `test/` with `-O2 -g` (Debug uses it). Then, in this directory:

```sh
M=~/dev/models/thingi
B=<build dir>
T=<scratch dir>

# main baseline (600 s cap) and the list
head -3320 $M/list.txt > $T/list3320.txt
xargs -P 7 -L 1 ./run_one.sh <main test_remesh> 600 < $T/list3320.txt > main_3320.txt
python3 mklist.py main_3320.txt all.txt

# impossible models
sed "s#^#$M/#; s#\$#.obj#" all.txt > $T/all_paths.txt
xargs -P 6 -n 20 $B/singhist < $T/all_paths.txt > all_sing.txt 2>/dev/null
python3 imp.py all_sing.txt impossible.txt

# this branch (300 s cap) and the score
xargs -P 9 -L 1 ./run_one.sh $B/test_remesh 300 < $T/all_paths.txt > s6_e2e.txt
python3 stat.py impossible.txt s6_e2e.txt
```

`run_one.sh` prints one line per model: `<id> rc=<code> t=<seconds> quads=<n> <first error line>`.
rc=142 is the timeout.
