// Replay of the finite test in absolute-shtuka:
// https://github.com/eliottcassidy2000/absolute-shtuka/blob/224b97d988ea6fe80db0feb5969bf7dc36447b3a/sources/project11-box-norm-repeat-multiplicity-exterior-precision.md
const v = (z, p) => {
  if (z === 0n) return Infinity;
  let k = 0;
  while (z % p === 0n) { z /= p; k++; }
  return k;
};
let checks = 0;
for (let m=1; m<=30; m++) for (const p of [2n,3n,5n,7n]) {
  const t=v(BigInt(m),p);
  for (let x=0n; x<=8n; x++) for (let y=x+1n; y<=10n; y++) {
    const s=v(y-x,p);
    let binom=1n, best=Infinity, log=0;
    for (let d=1; d<=m; d++) {
      binom=binom*BigInt(m+1-d)/BigInt(d);
      while (p**BigInt(log+1)<=BigInt(d)) log++;
      best=Math.min(best,v(binom*(y**BigInt(d)-x**BigInt(d)), p));
      const expected=s===0?Math.max(t-log,0):t+s;
      if(best!==expected) throw Error([m,p,x,y,d,best,expected].join(" "));
      checks++;
    }
  }
}
console.log(checks + " exact comparisons");
