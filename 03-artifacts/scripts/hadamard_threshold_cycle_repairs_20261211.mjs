import assert from "node:assert/strict";

function census(n) {
  const edges = [], bit = Array.from({length:n}, () => Array(n));
  for (let a=0;a<n;++a) for(let b=a+1;b<n;++b) {
    bit[a][b]=bit[b][a]=1n<<BigInt(edges.length);
    edges.push([a,b]);
  }
  let cycle=0n;
  for(let i=0;i<n;++i) cycle |= bit[i][(i+1)%n];
  const full=(1<<n)-1;
  const done=new Map([[0,new Set([0n])]]);
  function gen(s) {
    if(done.has(s)) return done.get(s);
    const ans=new Set();
    for(let i=0;i<n;++i) if(s>>i&1) {
      const rest=s^(1<<i);
      let star=0n;
      for(let j=0;j<n;++j) if(rest>>j&1) star|=bit[i][j];
      for(const t of gen(rest)) { ans.add(t); ans.add(t|star); }
    }
    done.set(s,ans); return ans;
  }
  let best=Infinity, hist={};
  for(const t of gen(full)) {
    let d=0,x=t^cycle;
    for(;x;x&=x-1n) ++d;
    if(d>best) continue;
    if(d<best){best=d; hist={};}
    let size=0;
    for(let i=0;i<n;++i) if(edges.some(([a,b])=>(a===i||b===i)&&Boolean(t&bit[a][b]))) ++size;
    hist[size]=(hist[size]||0)+1;
  }
  assert.equal(best,n-2);
  assert.deepEqual(hist,{3:n,4:2*n,5:2*n+(n===5?5:0)});
  return {n,best,hist,codewords:gen(full).size};
}
for(let n=5;n<=8;++n) console.log(census(n));