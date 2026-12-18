// Fifth split: exact Collatz descent tests on a shared t-cylinder.
// Run: node research/collatz_fifth_split_paired_probe.mjs 19
const depth = Number(process.argv[2] ?? 19);
if (!Number.isInteger(depth) || depth < 3 || depth > 24) throw Error("choose 3..24 bits");
const stride = 1n << BigInt(depth);
const md = 24576n * stride;
const initialSlope = 59049n * stride;

function probe(b, c, m) {
  let steps = 0, from = null, word = "";
  for (;;) {
    // On t=r+stride*s, the inequality is b-m + (c-md)*s < 0.
    if (c < md) {
      const start = b < m ? 0n : (b-m)/(md-c) + 1n;
      if (from === null || start < from) from = start;
    } else if (c === md && b < m) from = 0n;
    if (from === 0n) return {from, steps, word, b, c};
    if (c & 1n) return {from, steps, word, b, c};
    const a = b & 1n, f = 1n + 2n*a;
    b = (f*b+a)/2n;
    c = f*c/2n;
    steps++;
    word += String(a);
  }
}

let survivor = 0, eventual = 0, finiteStragglers = 0n, first = null;
const byMask = [0,0,0,0];
for (let r=0n;r<stride;r++) {
  const m = 25339n+24576n*r;
  const u = 54326n+59049n*r, v = u+6561n;
  const a = probe(u,initialSlope,m), b = probe(v,initialSlope,m);
  const mask = (a.from===0n ? 1:0) | (b.from===0n ? 2:0);
  byMask[mask]++;
  if (mask) continue;
  survivor++;
  let tail = a.from === null ? b.from : b.from === null ? a.from :
    a.from < b.from ? a.from : b.from;
  if (tail === null) eventual++;
  else finiteStragglers += tail;
  if (first === null) first=String(r);
}
console.log({depth,survivor,eventual,finiteStragglers:String(finiteStragglers),first,byMask});
