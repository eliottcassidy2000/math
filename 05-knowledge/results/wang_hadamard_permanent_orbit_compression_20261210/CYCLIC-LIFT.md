# Wang: cyclic prime-power orbit lift and a genuine blind prime

**Proved reduction; not the full Wang conjecture.** The
[mod-prime Paley II test](PALEY-II.md) has an exact hierarchy of higher
moduli. Also, the [seminar's quartic splitting obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796883792732279)
is realized by an actual Paley conference quotient, not just by formal
solutions of its congruences: q=6961, ℓ=59, e=2.

## Cyclic lift

Let an integer matrix B on a finite set X be invariant under simultaneous
row/column permutations by a cyclic group G of order ℓ^e. Assume G acts
freely on X. For 1 ≤ r ≤ e+1 let K be its unique subgroup of index
ℓ^(r−1) and s=|K|. Choose a representative x_i of each K-orbit and put

    W_r[i,j] = sum_{y in orbit j} B[x_i,y]^s.

Then per(B)=per(W_r) mod ℓ^r. If ℓ is odd and B is a sign matrix the
exponents disappear exactly, not just modulo ℓ, and W_r is the ordinary
K-orbit row-sum matrix.

Indeed, act by simultaneous conjugation on the permutations indexing the
permanent. Their G-orbits have sizes ℓ^j; all with j≥r vanish mod ℓ^r.
Because the subgroup lattice of a cyclic prime-power group is a chain,
the surviving orbits are precisely those fixed pointwise by K. A
K-equivariant permutation matches K-orbits and on every orbit is specified
by one image y of x_i. Its weight on that orbit is B[x_i,y]^s.
Summing over independently chosen images for each matching gives the
permanent above over the integers. At r=e+1 this is the tautological
uncompressed permanent; for smaller r the compression size is
|X|/ℓ^(e−r+1). This proof works for invariant polynomial weights too,
keeping the displayed powers. That is the marked version suggested by
the [joint marked pattern discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796883792234479):
specializing or collapsing marks before the powers need not preserve
coefficient information.

For Paley II with q+1=2ℓ^e, taking the same free subgroup of the
norm-one torus gives just 4ℓ^(r−1) rows for the mod-ℓ^r permanent.
This imports the seminar's finite-level residue distinction into the
Wang attack without identifying a first obstruction with an exact zero.

## Boundary witnesses

* If ℓ≡11 mod 24 and e is odd, q=2ℓ^e−1 is divisible by 3, so under
  the prime-power hypothesis q is a power of 3. The inert-prime sector
  of the first note therefore certifies it. Combining with the
  quadratic-residue test from the thread, any *actual* blindness at
  ℓ>3 has q≡1 mod 48.
* This does not clear the even-exponent rail. For q=6961=2·59²−1
  (prime by trial division up to 83), the exact torus quotient in the
  replay is [[−20,81],[81,20]]. Its four-by-four permanent is 21041288,
  divisible by 59. Independently a²+b²=6961 with a even and b odd forces
  |a|=20, |b|=81 by enumerating even a up to 82. Thus this blind class
  is intrinsic to the first torus residue, not a choice of signs.
  It is not a claim that the full permanent vanishes.
* The next 3-adic lift is still blind for q=17,53,4373,13121: the
  compressed 12×12 permanents are 18201600, 7203326976,
  6250361354099370003456, and 1698788671708001548631040, all divisible
  by nine. Exact examples, not a universal mod-nine theorem.
  The q=6961 next lift has 236 rows; no evaluation claimed.

The following standalone Node replay computes the pinned controls using
finite-field arithmetic over prime q and BigInt subset DP for the
compressed exact permanent. In the 59-adic example it evaluates just the
first stage.

```js
const replay = (q,l,e)=>{
 const mod=x=>((x%q)+q)%q, sq=new Set(Array.from({length:q-1},(_,i)=>mod((i+1)**2))), d=Array.from({length:q-1},(_,i)=>i+1).find(x=>!sq.has(x));
 const chi=x=>mod(x)===0?0:sq.has(mod(x))?1:-1, mul=([a,b],[c,e])=>[mod(a*c+d*b*e),mod(a*e+b*c)], power=(g,n)=>{let r=[1,0];while(n){if(n%2)r=mul(r,g);g=mul(g,g);n=Math.floor(n/2)}return r}, id=g=>g[0]===1&&g[1]===0;
 let g;for(let a=0;a<q&&!g;a++)for(let b=0;b<q&&!g;b++)if(mod(a*a-d*b*b)===1){let h=power([a,b],2);if(!id(power(h,l**(e-1))))g=h;}
 const inverse=x=>{let r=1,k=q-2;while(k){if(k%2)r=mod(r*x);x=mod(x*x);k=Math.floor(k/2)}return r};
 const label=([x,y])=>x?mod(y*inverse(x)):q;
 function compress(j){const ord=l**(e-j),h=power(g,l**j),unused=new Set(Array.from({length:q+1},(_,i)=>i)),O=[];while(unused.size){let t=unused.values().next().value, v=t===q?[0,1]:[1,t],v0=v;const a=[];for(let i=0;i<ord;i++){if(!unused.delete(label(v)))throw Error("overlap");a.push(v);v=mul(h,v);}if(v.some((x,i)=>x!==v0[i]))throw Error("open orbit");O.push(a);}const m=O.map(o=>O.map(t=>t.reduce((s,w)=>s+chi(o[0][0]*w[1]-o[0][1]*w[0]),0)));
 const A=[[1,1],[1,-1]],K=[[1,-1],[-1,-1]];const n=2*m.length, W=Array.from({length:n},(_,i)=>Array.from({length:n},(_,k)=>m[i>>1][k>>1]*A[i%2][k%2]+((i>>1)===(k>>1)?K[i%2][k%2]:0)));
 const dp=Array(1<<n).fill(0n);dp[0]=1n;const rows=new Uint8Array(1<<n);
 for(let mask=1;mask<dp.length;mask++){rows[mask]=rows[mask>>1]+(mask&1);let t=mask;while(t){const b=t&-t;dp[mask]+=BigInt(W[rows[mask]-1][31-Math.clz32(b)])*dp[mask^b];t^=b;}}
 const p=dp.at(-1),md=BigInt(l**(j+1));return {n,m,per:String(p),residue:String((p%md+md)%md)};
 }
 return l === 59 ? [compress(0)] : [compress(0),compress(1)];
};
for (const [q,l,e] of [[17,3,2],[53,3,3],[4373,3,7],[13121,3,8],[6961,59,2]]) {
  console.log(q, JSON.stringify(replay(q,l,e)));
}
```
