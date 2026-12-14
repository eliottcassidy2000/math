# A connected tree nearly attains the logarithmic support bound

[Cauchy's dissociated support theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/bd6eaf7e658f7c597ff382c88cf16d412efa0887) gives at most floor(log₂ |G|) active edges and has a sharp abstract scalar example. This note realizes the lower bound up to O(log log |G|) on an actual connected triangle-free shore host. It still uses a synthetic subadditive loss table, not an evaluation of the physical Catalan losses.

For a balanced tree, assign scalar coefficients h_e with the sum incident to every vertex equal to one. Then Σ_e h_e b_e=W is exactly the condition on the edge sums b_uv=r_u+r_v for total W: arbitrary edge labels reconstruct r from one free root, and the root cancels from mass because the two shores are balanced. The scalar coefficient identity reads that mass from the reconstructed labels.

**Realize a prescribed denomination d≥2.** Start with an edge of weight d. At each endpoint add d−1 branches that begin with weight −1; end each such −1 in a new internal vertex with two fresh weight-1 leaves. The incident sum is d−(d−1)=1 at the endpoints, −1+1+1=1 at the branch vertices, and 1 at each leaf. Link any number of disjoint such gadgets in a path using weight-zero edges. The result remains a tree; its shore sizes are equal since summing the incident equations over either shore gives the same edge-weight sum. In particular the negative charges are all −1, regardless of how large a denomination is.

**Separate the forced negative charges from the binary digits.** For r≥2 put A=r+1, and use denomination gadgets d_i=A·2^i for 0≤i<r. Choose odd m=r A·2^r+1 and target W=A(2^r−1) modulo m. The shared residue cost ℓ(b) is the least nonnegative representative of b, so a solution of cost at most r is a sum of at most r coins (the edge coefficients with multiplicities); zero coins of weight 0 can be discarded. The modulus is big enough that a congruence to W in this budget is an integer equality. Reducing it modulo A makes the difference of the counts of +1 and −1 coins zero, since its absolute value is at most r<A. After dividing by A the large coins must sum to 2^r−1. Binary carrying proves that this needs at least r coins, with equality only when every denomination appears once. Thus no unit coins are used, the cost is r, and the *unique* optimum on edges has r nonzero labels. Since m=Θ(r² 2^r), this is within O(log log m) of the universal support bound even on trees.

The gadget is necessary to make the graph ledger honest: dropping the compensating branches leaves incident sums unequal. The scale A hides none of the negative labels; the low-digit congruence prevents them from doing useful work within the allowed cost. This verifies graph realizability, not that any particular true Catalan loss table has this extremizer.

## Replay (Node.js)

```js
for(let r=2;r<=8;r++){
 const A=r+1,d=Array.from({length:r},(_,i)=>A*2**i),W=A*(2**r-1),m=r*A*2**r+1;
 let n=0;const E=[],take=()=>n++,add=(u,v,h)=>E.push([u,v,h]);let last=null;
 for(const h of d){
  const u=take(),v=take();add(u,v,h);
  if(last!==null)add(last,u,0);last=v;
  for(const endpoint of [u,v])for(let j=1;j<h;j++){
   const a=take(),b=take(),c=take();add(endpoint,a,-1);add(a,b,1);add(a,c,1);
  }
 }
 const s=Array(n).fill(0);for(const [u,v,h] of E){s[u]+=h;s[v]+=h}
 if(E.length!==n-1||s.some(x=>x!==1))throw Error("tree or ledger");
 let bank=new Set([0]);
 for(let k=1;k<=r;k++){
   bank=new Set([...bank].flatMap(x=>[-1,1,...d].map(z=>x+z)));
   if(bank.has(W)!==(k===r))throw Error("coin bound");
 }
 console.log({r,m,W,edges:E.length});
}
```
