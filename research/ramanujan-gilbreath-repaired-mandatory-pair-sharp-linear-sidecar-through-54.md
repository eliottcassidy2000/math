# Sharp linear sidecar cost for the repaired mandatory product pair

Take the [three-exclusion guard](https://github.com/eliottcassidy2000/math/blob/163c7030bf2d9ef39340eb98d432c61ef57bff61/research/gilbreath-guarded-products-two-ended-stop-and-terminal-height.md): skip site 7 in row 2, and sites 3 and 11 in row 4. Sites are zero-based in increasing-factor order. This note treats injectivity of those **two fixed guarded rows**, not minimum reads for an arbitrary fault-tolerant bank.

The least additional binary linear information is one bit at widths 44–45, two at 46–47, three at 48–49, and four at 50–54. Below 44 the pair already distinguishes every mask. The upper bounds use **just one side's unsigned heights**, read in the binary or affine-binary model; the lower bounds apply to *every* fixed collection of linear binary reads, not only heights and not only on one end. We count height at depth zero as an allowed raw-endpoint read. The last two columns count optimal fixed banks of named depths, with the large-factor end designated left (the same possible linear functional read at two different edges has two different names).

| Width | Additional bits | One optimal left depth bank | Left-only optimal banks | Both ends allowed |
|---:|---:|---|---:|---:|
| 44 | 1 | 0 | 14 | 18 |
| 45 | 1 | 1 | 12 | 16 |
| 46 | 2 | 0, 2 | 84 | 144 |
| 47 | 2 | 1, 3 | 20 | 44 |
| 48 | 3 | 0, 2, 4 | 253 | 498 |
| 49 | 3 | 1, 3, 5 | 52 | 228 |
| 50 | 4 | 0, 2, 4, 6 | 2968 | 10223 |
| 51 | 4 | 1, 3, 5, 7 | 220 | 2845 |
| 52 | 4 | 2, 4, 6, 8 | 1321 | 7413 |
| 53 | 4 | 3, 5, 7, 9 | 269 | 3165 |
| 54 | 4 | 4, 6, 8, 10 | 1683 | 10015 |

In particular the first unsigned height alone repairs the two products at width 45 but not 46. At 46 and 47 a witness is the earliest product relation, between supports {14,31,32} and {17,19,43}, extended by common sites. For the binary boundary profile fixed to 010 at **both** ends, the first ambiguity is at width 47: through 45 there is no relation avoiding the last two sites, and at width 46 every relation hits at least one of the six frozen sites. This sharpens the [explicit width-47 two-ended witness](https://github.com/eliottcassidy2000/math/blob/163c7030bf2d9ef39340eb98d432c61ef57bff61/research/gilbreath-guarded-products-two-ended-stop-and-terminal-height.md) for the stated frozen prefixes; it does not prove that *every* possible first-hit/drop read encodes a frozen prefix.

## Mechanism: real valuations, binary support subspaces

On a product collision, subtract the two support vectors and keep its signed ternary valuation relation. Its reduction modulo two is the symmetric difference D of the supports. An unsigned binary height is XOR, so the left height at depth d separates D exactly when the indices k in D with (M−1−k)&d = M−1−k occur an odd number of times. This follows by expanding (1+z)^d in characteristic two as the product of (1+z^(2^i)) over the nonzero binary digits of d. To read from the small-factor end, substitute k for M−1−k.

The important extra structure is that the set of possible symmetric differences contains **every nonzero vector of a literal binary subspace**, even though it is not itself usually a subspace. For widths 44,46,48,50 the respective subspace dimensions are 1,2,3,4. Each nonzero vector in these spaces is a verified symmetric difference of some *integer* valuation collision; it need not be a difference between members of one common fiber. A binary linear map with fewer bits has a nonzero kernel vector on this subspace and therefore misses a collision. These certificates extend by zero support to every greater width. This is stronger than simply searching height combinations and is separate from lower bounds for arbitrary nonlinear or adaptive bits.

Exact verification identifies the possible ternary relations by reducing the valuation matrix modulo 1009, enumerating all ternary free entries and checking exact products with the named guard. A two-valued height read fixes a binary linear form; for a given bank it remains only to verify that each difference is hit by some selected height. Count optimal banks by taking the union of the per-depth separation masks. The archived [two-sheet Smith diagram](https://github.com/eliottcassidy2000/math/commit/b4e2bf720031f05a82cd6bd0880c83797509c79e) offers the relevant distinction: imposing the binary mark after obtaining exact integral kernel witnesses is not equivalent to replacing the valuation problem by a flat binary rank calculation. The [actual-prime first-height obstruction for full guards](https://github.com/eliottcassidy2000/math/blob/b0de9200124847fb7f627648ba12faf4b6d833fc/research/ramanujan-gilbreath-unsigned-first-height-mandatory-products-on-actual-primes.md) is a separate arithmetic model.

## Exact replay

```js
function solve(M,G=[]){
 const P=1009,z=x=>(x%P+P)%P,inv=[0,1],Q=new Map();
 for(let j=2;j<P;j++)inv[j]=P-(Math.floor(P/j)*inv[P%j])%P;
 for(let j=0;j<M;j++)for(let c of [2,4]){if(G.some(([a,b])=>a===c&&b===j))continue;let n=4*j+c;
 for(let p=2;p<=n;p++)if(n%p===0){let k=c+':'+p;if(!Q.has(k))Q.set(k,Array(M).fill(0));while(n%p===0){Q.get(k)[j]++;n/=p;}}}
 const R=[...Q.values()],pv=[],free=[]; let r=0;
 for(let j=0;j<M;j++){let k=r;while(k<R.length&&!R[k][j])k++;if(k===R.length){free.push(j);continue;}
 [R[k],R[r]]=[R[r],R[k]];let u=inv[R[r][j]];R[r]=R[r].map(v=>z(v*u));
 for(let i=0;i<R.length;i++)if(i!==r&&R[i][j]){let w=R[i][j];R[i]=R[i].map((v,l)=>z(v-w*R[r][l]));}
 pv.push(j);r++;
 }
 if(free.length>13)return {free:free.length};
 const out=[],x=Array(M).fill(0),D=pv.map((j,h)=>free.map(k=>R[h][k]));
 function go(i){if(i<free.length){for(let a of [-1,0,1]){x[free[i]]=a;go(i+1);}return;}
 if(!free.some(j=>x[j]))return;for(let h=0;h<pv.length;h++){const a=z(-D[h].reduce((v,w,k)=>v+w*x[free[k]],0));if(a>1&&a!==1008)return;x[pv[h]]=a===1008?-1:a;}
 if(x.find(a=>a)!==1)return;const A=[],B=[];for(let j=0;j<M;j++){if(x[j]===1)A.push(j);if(x[j]===-1)B.push(j);}
 const prod=(c,a)=>a.reduce((v,j)=>v*BigInt(G.some(([u,w])=>u===c&&w===j)?1:4*j+c),1n);
 if(![2,4].every(c=>prod(c,A)===prod(c,B)))throw Error("not exact");
 out.push({A,B,firstEqual:!!x[M-1]===!!x[M-2],lowEqual:!!x[0]===!!x[1]}); }
 go(0);return {free:free.length,out};
}
function banks(M,R,both){
 const pop=n=>{let z=0; for(;n;n&=n-1)z++;return z;};
 const cases=[];for(let t=0;t<(both?2:1);t++)for(let j=0;j<M;j++){let v=0n;R.forEach(({A,B},i)=>{const d=A.concat(B).map(k=>t?k:M-1-k);if(d.reduce((s,k)=>s+ +((j&k)===k),0)&1)v|=1n<<BigInt(i);});if(v)cases.push({v,t,j});}
 const U=(1n<<BigInt(R.length))-1n,O=Array(cases.length+1).fill(0n);for(let i=cases.length-1;i>=0;i--)O[i]=O[i+1]|cases[i].v;
 let witness=[],count=0;
 function go(i,k,m,s){if(!k){if(m===U){count++;if(!witness.length)witness=s.map(x=>[x.t,x.j]);}return;}if(i+k>cases.length||(m|O[i])!==U)return;
 for(;i+k<=cases.length;i++){const a=cases[i],n=m|a.v;if(m===n)continue;go(i+1,k-1,n,s.concat([a]));}}
 for(let k=0;k<10;k++){go(0,k,0n,[]);if(count)return {k,count,witness};}return null;
}
const G=[[2,7],[4,3],[4,11]], P=[
 [44,["8802536144896"]],
 [46,["8802536144896","44259676283232"]],
 [48,["184724551647856","149540209062704","140743931332096"]],
 [50,["184724551647856","8802536144896","140743931332096","571750509203792"]]
];
const R=new Map();
for(let M=43;M<=54;M++)R.set(M,solve(M,G).out);
if(R.get(43).length)throw Error('early product collision');
for(const [M,B] of P){
 const F=new Set(R.get(M).map(({A,B})=>A.concat(B).reduce((s,j)=>s|(1n<<BigInt(j)),0n)));
 let S=[0n];for(const v of B.map(BigInt))S=S.concat(S.map(w=>v^w));
 if(new Set(S).size!==S.length||S.slice(1).some(x=>!F.has(x)))throw Error('binary subspace');
}
const expected=[[44,1,14,18],[45,1,12,16],[46,2,84,144],[47,2,20,44],[48,3,253,498],[49,3,52,228],[50,4,2968,10223],[51,4,220,2845],[52,4,1321,7413],[53,4,269,3165],[54,4,1683,10015]];
for(const [M,k,c0,c1] of expected){
 const a=banks(M,R.get(M),false), b=banks(M,R.get(M),true);
 if(a.k!==k||b.k!==k||a.count!==c0||b.count!==c1)throw Error('named height banks');
}
const frozen=(M,d)=>d.some(j=>j<3||j>=M-3);
if(R.get(46).some(({A,B})=>!frozen(46,A.concat(B)))||
  !R.get(47).some(({A,B})=>!frozen(47,A.concat(B))))throw Error('frozen 010');
```

AI-assisted proof and exact calculation.
