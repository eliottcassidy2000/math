// Node.js; no dependencies. Bit t of a column is its value at time t.
const assert = require('node:assert/strict');
const build = (P, cap=1e6)=>{const M=(1n<<BigInt(P))-1n,id=new Map(),s=[],adj=[];function add(a,b){let k=(a<<BigInt(P))|b;if(!id.has(k)){id.set(k,s.length);s.push([a,b]);}return id.get(k);}add(0n,M);for(let i=0;i<s.length&&i<cap;i++){let [a,b]=s[i],c=a|b;for(let d=1;d<P;d*=2)c^=c<<BigInt(d);if((c>>BigInt(P-1))&1n)adj[i]=[];else{c=(c<<1n)&M;adj[i]=[add(b,c),add(b,c^M)];}}return {s,adj,P,M};};
const quotient = undefined;

for (const [P, N, L] of [[4,1,0], [8,7,2], [16,15,3], [32,527,13], [64,42943,102]]) {
  const {s,adj} = build(P);
  const active = new Set([7]); // (0xAAAA...,0xCCCC...) after 1000
  for (const i of active) for (const j of adj[i]) active.add(j);
  assert.equal(active.size,N);
  let frontier = new Map([[7,1n]]), k=0, mass=0n;
  const leaves=[];
  while(frontier.size) {
    assert(k<=L);
    let next=new Map(), d=0n;
    for(const [i,n] of frontier) {
      if(!adj[i].length) d+=n;
      else for(const j of adj[i]) next.set(j,(next.get(j)||0n)+n);
    }
    mass+=d<<BigInt(L-k);
    leaves.push(d.toString());
    frontier=next;k++;
  }
  assert.equal(k,L+1);
  assert.equal(mass,1n<<BigInt(L));
  const reduced=quotient(P,250000);
  assert.equal(reduced.cycles,0);
  assert.equal(reduced.max,L);
  console.log(P,N,reduced.states,L,leaves.join(','));
}
const word='10000100100001000000000011010000110001100011001001111010110001101100011001001110010000100111000010000110000';
const a=BigInt('0b'+word.split('').reverse().join(''));
const m=(1n<<107n)-1n;
let b=a;
for(let j=0;j<64;j++) b^=((b<<1n)|(b<<2n))&m;
assert.equal(a^b,1n<<106n);
if(process.argv.includes('--next')) console.log(quotient(128,250000));
