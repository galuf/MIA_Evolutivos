#!/usr/bin/env bash
# Runs the original C++ programs and their Java ports on the same inputs, with
# fixed random seeds, and checks that both write exactly the same results.
#
# Usage (from the repository root):  java17/scripts/compare_with_cpp.sh
# Needs g++, make and a JDK 17 or newer.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT

echo "Building C++ in $WORK/cpp"
cp -r "$ROOT/src" "$WORK/cpp"
( cd "$WORK/cpp" && rm -f ./*.o hypertrain2 hypertrain22 hypertest hypertrainp hypertrainp2 hypertrainp3 && make -s >/dev/null )

echo "Building Java in $WORK/java"
mkdir -p "$WORK/java"
javac -nowarn -d "$WORK/java" $(find "$ROOT/java17/src/main/java" -name '*.java')

CPP="$WORK/cpp"
JAVA=(java -cp "$WORK/java" hypernetwork.Main)

# program | parameter file | data file | epochs | population ("-" for none) | seeds
CASES=(
  "hypertrain2|4bit/param4-2.txt|4bit/data4parity|3000|-|12345 67890"
  "hypertrain22|4bit/param4-2.txt|4bit/data4parity|3000|-|12345 67890"
  "hypertrainp|4bit/param4-2.txt|4bit/data4parity|500|10|12345 67890"
  "hypertrainp2|4bit/param4-2.txt|4bit/data4parity|1500|10|12345 67890"
  "hypertrainp3|4bit/param4-2.txt|4bit/data4parity|1500|10|12345 67890"
  "hypertrain2|4bit/param4-2.txt|4bit/data4parity|3000|-|22 22007"
  "hypertrainp|4bit/param4-2.txt|4bit/data4parity|500|10|44 44007"
  "hypertrainp2|4bit/param4-2.txt|4bit/data4parity|1500|20|33 33007"
  "hypertrainp3|4bit/param4-2.txt|4bit/data4parity|1500|20|55 55007"
  "hypertrain2|6bit/param6-1.txt|6bit/data6parity|600|-|1002906142 72738"
  "hypertrain22|6bit/param6-1.txt|6bit/data6parity|600|-|1002906142 72738"
  "hypertrainp|6bit/param6-1.txt|6bit/data6parity|60|10|1002906142 72738"
  "hypertrainp2|6bit/param6-1.txt|6bit/data6parity|60|10|1002906142 72738"
  "hypertrainp3|6bit/param6-1.txt|6bit/data6parity|60|10|1002906142 72738"
  "hypertrainp2|experimentos/2x2bitmulti/param8.txt|experimentos/2x2bitmulti/data2x2.txt|150|10|1501214808 65968"
  "hypertrainp3|experimentos/2x2bitmulti/param8.txt|experimentos/2x2bitmulti/data2x2.txt|150|10|1501214808 65968"
  "hypertrainp|experimentos/SubDataSet1/param10-6-i2.txt|experimentos/SubDataSet1/Data.csv|4|4|777 7007"
)

# Lines that differ by nature: run time, clock-based dates, and the note some
# JVMs print when JAVA_TOOL_OPTIONS is set.
clean() { grep -v -E '^## (Runtime|Started at|Ended at|Begins at|Ends   at)|^Picked up JAVA_TOOL_OPTIONS' "$1" || true; }

fail=0
n=0
for c in "${CASES[@]}"; do
  IFS='|' read -r prog param data epochs pop seeds <<<"$c"
  n=$((n + 1))
  for side in cpp java; do
    d="$WORK/run$n/$side"; mkdir -p "$d"
    sed "s/^seeds .*/seeds $seeds/" "$ROOT/$param" > "$d/p.txt"
    cp "$ROOT/$data" "$d/data"
  done
  args=(p.txt data "$epochs" res.txt)
  [ "$pop" != "-" ] && args+=("$pop")
  ( cd "$WORK/run$n/cpp" && "$CPP/$prog" "${args[@]}" > out.txt 2> err.txt && "$CPP/hypertest" p.txt data 1 > test.txt )
  ( cd "$WORK/run$n/java" && "${JAVA[@]}" "$prog" "${args[@]}" > out.txt 2> err.txt && "${JAVA[@]}" hypertest p.txt data 1 > test.txt )
  status="same"
  for f in res.txt p.txt-organism.txt out.txt err.txt test.txt; do
    if ! diff -q <(clean "$WORK/run$n/cpp/$f") <(clean "$WORK/run$n/java/$f") >/dev/null; then
      status="DIFFERENT ($f)"; fail=1
    fi
  done
  last=$(clean "$WORK/run$n/cpp/res.txt" | grep -v '^##' | tail -1 | cut -f1-2)
  printf '%-13s %-38s pop %-3s seeds %-18s -> %-14s %s\n' "$prog" "$data" "$pop" "$seeds" "$(echo "$last" | tr '\t' ' ')" "$status"
done

if [ "$fail" -ne 0 ]; then
  echo "Some runs differ."
  exit 1
fi
echo "All $n runs are identical between C++ and Java."
