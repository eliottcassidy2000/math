# The bulk run questions split into parity, zero, and positive divisibility

Following [Weil's near-dyadic shore identity](https://github.com/eliottcassidy2000/math/blob/a230ef00369b404ff8255c2a0e17fb260244788d/research/weil-gilbreath-near-dyadic-prime-shore-fibres-and-fault-budget.md), let A_i=(p_i−1)/2 for odd consecutive primes and write Y_d for its depth-d absolute differences. For a power of two P and 1≤s<P, put d=P−s and let h be the least power of two ≥s. At parity, D^s Y_d is the P-index chord word C_i=A_i+A_(i+P) mod2.

**Exact long-run dictionary.** Start from a maximal run of M zeros in C. On its M+s output cells the level-d parity solves D^s y=0 and extends periodically with period h. If M+s≥h, the output is constant exactly when its first s values agree. In that case the resulting run is maximal: the first nonzero chord at either available endpoint forces the neighboring output bit to be opposite. Conversely every maximal constant-output run of length at least h and strictly greater than s arises this way, by applying D^s and the same extension. The strict condition matters only when s=h. This replaces a long parity run by an exact adjacent prime-residue comparison at separation P and one local seed, not a claim of independent signs.

## Actual prime census through 10^8, depths 1–64

All rows start with the odd prime 3, using every consecutive odd prime ≤10^8. The counts below are run lengths and the mod-3 inclusive column allows zero.

| Depth | Odd | Exactly zero | Positive multiples of 3 | Positive multiples of 5 | Multiples of 3 including zero |
|---:|---:|---:|---:|---:|---:|
| 25 | 21 | 22 | 9 | 7 | 22 |
| 27 | 22 | 20 | 8 | 8 | 20 |
| 29 | 29 | 20 | 8 | 5 | 25 |
| 30 | 26 | 28 | 11 | 8 | 28 |
| 31 | 24 | 27 | 9 | 8 | 27 |
| 32 | 21 | 26 | 15 | 10 | 26 |

The global odd record is 29 at depth 29, root 12182279. All 29 are *literal ones*; the same interval gives 28 literal zeros at depth 30. The P=32 chord replay independently finds 26 matching residue comparisons at that root, the longest chord run in the whole sample. Its depth-29 seed is constant, so 26+3 exactly gives the 29. At depth 31 the same chord run is even. The global positive mod-3 record is 15 at depth 32, root 41305039: three 9s, four 15s, four 18s and four 24s. The global positive mod-5 record is 12 at depth 24, root 39667351. The independent trial-division check below verifies all these witnesses, plus a depth-29 inclusive mod-3 run of 25 with only four nonzero entries.

## Which uniform statements can hold

[Shiu's theorem on strings of congruent consecutive primes](https://www.cambridge.org/core/journals/journal-of-the-london-mathematical-society/article/abs/strings-of-congruent-primes/72849BC6261272AEC21BBEA94E2CAFBE) implies an unconditional obstruction: for every integer m≥2 and every requested finite run length and finite depth cutoff, choose a long enough consecutive-prime block all 1 mod 2m. All normalized entries are then zero mod m, and all descendant entries are multiples of m. Thus there can be **no absolute uniform bulk ceiling** on even runs or on divisibility runs that count zero, even at one fixed depth. This does not preclude an x-dependent bound, a bound with a fixed raw gap cap, a bound on *odd* runs, or one on *positive* multiples. It does not touch the leading Gilbreath wall.

For the positive version there is an exact local criterion at every integer modulus m: a run of L positive multiples of m at depth d is equivalent to L+1 consecutive entries at depth d−1 in one residue class, with **no adjacent equality**. Thus zero masks omit a genuinely necessary condition. If the preceding local spread is <2m, those entries must alternate between just two heights separated by m, so the output is a constant m-run and the next layer is zero. This is why preserving the magnitude spread and adjacency is a useful extra test for a magnitude-aware proof attempt.

```js
function scan(U,maxDepth){
const a=new Uint8Array(1+(U>>1)),p=[];
for(let x=3;x<=U;x+=2)if(!a[x>>1]){p.push(x);if(x*x<=U)for(let j=x*x;j<=U;j+=2*x)a[j>>1]=1;}
let g=new Int32Array(p.length-1);
for(let i=0;i<g.length;i++)g[i]=(p[i+1]-p[i])/2;
const out=[];
for(let d=1;d<=maxDepth;d++){
 let n=g.length+1-d,O=0,Z=0,T=0,F=0,D=0,V=[[0,0],[0,0],[0,0],[0,0],[0,0]];
 for(let i=0;i<n;i++){
 const x=g[i];O=(x&1)?O+1:0;Z=x===0?Z+1:0;T=x>0&&x%3===0?T+1:0;F=x>0&&x%5===0?F+1:0;D=x%3===0?D+1:0;
 if(O>V[0][0])V[0]=[O,i-O+1];if(Z>V[1][0])V[1]=[Z,i-Z+1];if(T>V[2][0])V[2]=[T,i-T+1];if(F>V[3][0])V[3]=[F,i-F+1];if(D>V[4][0])V[4]=[D,i-D+1];
 }
 out.push([d,V.map(([l,i])=>[l,p[i],p[i+d+l-1]])]);
 if(d<maxDepth)for(let i=0;i<n-1;i++)g[i]=Math.abs(g[i+1]-g[i]);
}
return [p.length,out];
}
const scanResult=scan(100000000,64);
const wanted=[[25,[[21,27454181,27454997],[22,39429977,39430829],[9,66854651,66855431],[7,34261399,34262083],[22,39429977,39430829]]],[27,[[22,41977697,41978617],[20,39429977,39430829],[8,35461967,35462633],[8,6752219,6752813],[20,39429977,39430829]]],[29,[[29,12182279,12183173],[20,41977697,41978617],[8,30097913,30098741],[5,4957691,4958231],[25,32701043,32701891]]],[30,[[26,20394499,20395423],[28,12182279,12183173],[11,71407513,71408173],[8,8428759,8429503],[28,12182279,12183173]]],[31,[[24,24733747,24734837],[27,12182279,12183173],[9,58928099,58928809],[8,54229081,54229907],[27,12182279,12183173]]],[32,[[21,7806241,7807031],[26,12182279,12183173],[15,41305039,41306009],[10,34633693,34634291],[26,12182279,12183173]]]];
if(JSON.stringify(scanResult[1].filter(([d])=>[25,27,29,30,31,32].includes(d)))!==JSON.stringify(wanted))throw Error("census");
function chord(N,P,ss){
const a=new Uint8Array(1+(N>>1)),p=[];
for(let x=3;x<=N;x+=2)if(!a[x>>1]){p.push(x);if(x*x<=N)for(let j=x*x;j<=N;j+=2*x)a[j>>1]=1;}
let c=0,M=0,root=0,out=ss.map(s=>({s,h:2**Math.ceil(Math.log2(s)),D:Array.from({length:P-s+1},(_,i)=>i).filter(i=>(i&(P-s))===i),lanes:[0,0],max:[[0,0],[0,0]],joint:0})),hist={},shared={};
for(let i=0;i<=p.length-P;i++){if(i<p.length-P&&((p[i]^p[i+P])&2)===0){c++;continue;}if(!c)continue;const j=i-c;if(c>M){M=c;root=p[j];}
 let stamp="";for(let item of out){const {s,h,D}=item;if(c+s<h){stamp+=".";continue;}let b=-1;for(let k=0;k<s;k++){let y=0;for(const d of D)y^=(p[j+k+d]>>1)&1;if(b<0)b=y;else if(b!==y){b=2;break;}}
 stamp+=b<2?String(b):"x";if(b<2){item.lanes[b]++;if(c+s>item.max[b][0])item.max[b]=[c+s,p[j]];}
 }
 hist[stamp]=(hist[stamp]??0)+1;if(!shared[stamp])shared[stamp]=[p[j],c];c=0;
}
return {n:p.length,M,root,out,hist,shared};
}
const C=chord(100000000,32,[1,3,5,7]);
if(C.M!==26||C.root!==12182279||C.out[1].max[1].join()!=="29,12182279")throw Error("chord");
function one(root,end,d){const p=[];for(let n=root;n<=end;n+=2){let ok=true;for(let j=3;j*j<=n;j+=2)if(n%j===0){ok=false;break;}if(ok)p.push(n);}
 let a=p.map(x=>(x-1)/2);for(let i=0;i<d;i++)a=a.slice(1).map((x,j)=>Math.abs(x-a[j]));return a;}
for(const [q,a] of [[[12182279,12183173,29],[1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1]],[[12182279,12183173,30],[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0]],[[41305039,41306009,32],[9,9,9,15,15,15,15,18,18,18,18,24,24,24,24]],[[39667351,39667961,24],[20,20,20,20,5,5,5,5,5,5,5,5]],[[32701043,32701891,29],[0,0,0,0,0,0,0,0,0,0,0,0,0,0,3,3,0,0,3,3,0,0,0,0,0]]])if(one(...q).join()!==a.join())throw Error("independent trial");
```
