// Node.js. Exact bitset and integer arithmetic.
const cap = 2000000;
function values(d) {
  const out=[0]; let v=1n;
  for (let j=1;v<=BigInt(cap);j++) {
    out.push(Number(v));
    v=v*BigInt(j+d)/BigInt(j);
  }
  return out;
}
function missing(ranks) {
  let bits=1n;
  const mask=(1n<<BigInt(cap+1))-1n;
  for(const d of [...ranks].reverse()) {
    let next=0n;
    for(const x of values(d)) next|=bits<<BigInt(x);
    bits=next&mask;
  }
  const s=[...bits.toString(2)].reverse().join("");
  const out=[];
  for(let n=0;n<=cap&&out.length<5;n++) if(s[n]!=="1") out.push(n);
  return out;
}
for(const [r,e] of [
    [[2,3,6],[61,117,145,306,432]],
    [[2,4,8],[32,40,58,62,103]],
    [[2,4,8,8],[527,768,929,1109,1184]],
    [[2,4,4],[14,24,32,49,54]],
    [[2,3,6,12],[]], [[2,3,6,18,36],[]],
    [[2,3,6,24,24],[]], [[2,3,6,16,48],[]], [[2,3,6,15,60],[]]]) {
  const got=missing(r);
  if(String(got)!==String(e)) throw Error(JSON.stringify({r,got,e}));
  console.log(r,got);
}
function choose(n,d) {
  if(n<d)return 0n;
  let v=1n;
  for(let i=1n;i<=d;i++)v=v*(n-i+1n)/i;
  return v;
}
for(const p of [2,3,5,7]) for(let a=1;a<=3;a++) for(let k=1;k<=4;k++) {
  const m=BigInt(p**k), d=BigInt(p**a);
  const residues=new Set();
  for(let x=0n;x<m;x++)residues.add(choose(d*x,d)%m);
  if(BigInt(residues.size)!==m)throw Error(JSON.stringify({p,a,k}));
}
console.log("All 48 prime-power residue checks passed.");
