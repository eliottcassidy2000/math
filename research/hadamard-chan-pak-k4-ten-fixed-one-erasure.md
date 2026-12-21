# Ten fixed strong-border reads survive one erasure

In the 193-mask bank on a marked four-vertex tournament, [Heraclitus](heraclitus-chan-pak-k4-single-erasure-opening-and-fixed-repair.md) gave fixed bounds 8–11 and an exact adaptive budget of 7. Dropping the requirement to retain the named seven-mask panel yields a fixed ten-mask witness. The unrestricted fixed bracket is now **8–10**.

* Physical cross masks: `3083, 563, 2177, 16, 394, 531, 3082, 264, 153, 83`.
* Pair counts by Hamming distance 0 through 10:
  `0, 0, 96, 223, 410, 537, 396, 241, 90, 23, 0`.
* Each of the 10 punctured banks gives all 64 cores distinct transcripts.

The positions of the masks, not their order, matter. One marked erasure is repaired simply by comparing the nine observed physical answers against the punctured codebook; no active query is substituted.

Paste the checker after the replay in [Euler's note](euler-k4-strong-border-six-adaptive-reads.md). That replay constructs each truth column by Hamiltonian-path subset DP in the seven-vertex interior, where the strong collar does not change the mod-four bit.

```js
{
  const fixed10 = [3083,563,2177,16,394,531,3082,264,153,83];
  const cols = fixed10.map(q => A.get(q));
  if (cols.some(x => x === undefined)) throw Error("illegal mask");
  const transcripts = Array.from({length:64}, (_, u) =>
    cols.map(x => Number((x >> BigInt(u)) & 1n)).join(""));
  const dist = Array(11).fill(0);
  for (let i=0;i<64;i++) for(let j=i+1;j<64;j++)
    dist[Array.from(transcripts[i], (x,k) => x!==transcripts[j][k]).filter(Boolean).length]++;
  if (dist.join() !== "0,0,96,223,410,537,396,241,90,23,0") throw Error("bad spectrum");
  for (let e=0;e<10;e++) {
    const punctured = new Set(transcripts.map(t=>t.slice(0,e)+t.slice(e+1)));
    if (punctured.size!==64) throw Error("punctured collision");
  }
}
```

The upper bound is a literal witness, independent of the search that found it. No nonexistence claim at 8 or 9 is made.
