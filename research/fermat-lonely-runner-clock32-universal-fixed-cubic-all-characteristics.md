# Clock 32: exactly eight single-cubic fixed repairs, over all odd characteristics

Extend the [stable-base ≤32 census](https://github.com/eliottcassidy2000/math/blob/6adb033ac2e7caac0ca3381b9d755ece2b89af18/research/lonely-runner-exact-base-spectrum-loss-through-clock32.md) and [one-cubic short-base bank](https://github.com/eliottcassidy2000/math/blob/b6f5132fef41f37535a65d4ff2c69369eccf72f8/research/lonely-runner-one-fixed-cubic-all-short-base-characteristics.md). Here the **clock itself** is 32; there is no restriction on the characteristic's stable base. This includes characteristics whose eventual base is larger than 32. Exactly eight translation classes of offset triples suffice, with the singleton:
```
(1,7) (1,10) (2,5) (2,6) (2,8) (2,10) (2,12) (2,13).
```
The singleton alone fails (e.g. characteristic 97). Thus the optimum is one additional fixed cubic. Every mask has an integral two-entry certificate, with right-hand side 2, even though coefficients depend on the mask. This is not a result at clock 64 or a continuous runner proof.

## Exhaustiveness

Write M=16, N=32. The sign polynomial F has norm divisible by exactly 2^(M−1) and absolute norm ≤M^(M/2), so its odd norm ≤2^17, as in the [norm proof](https://github.com/eliottcassidy2000/math/blob/1e12bb756bf7a49a6802df123cad4ab5a6ce47fb/research/gauss-lonely-runner-adaptive-cubic-all-dyadic-clocks.md). A lost Frobenius orbit in characteristic p has degree f=ord_32(p); it costs p^f in this odd norm. There are exactly 770 candidates (756 of degree one, 12 of degree two, and p=7,3 in degrees 4,8). The latter two are loss-free by the exact short-base reduction and prior census. The other candidates are tested at a representative primitive root using eight-plus-eight subset-sum matching; odd-power conjugation permutes the signed masks so that a failure at any root occurs also at the representative for another mask. For all successful candidates test every named Frobenius orbit of primitive roots and every singleton-zero word. The 68 bad characteristics are:
```
97, 193, 257, 353, 449, 577, 641, 673, 769, 929, 1153, 1217, 1249, 1409, 1601, 1697, 2017, 2081, 2113, 2273, 2593, 2657, 2753, 3041, 3137, 3329, 3361, 3457, 4129, 4481, 4673, 4801, 4993, 5153, 5281, 5441, 6113, 6337, 7297, 7393, 8513, 8609, 8737, 9857, 10273, 11681, 12097, 12161, 13121, 13217, 13441, 13633, 14401, 16417, 16673, 16993, 17569, 17761, 19073, 21121, 21313, 31489, 35393, 49121, 49409, 53441, 70529, 17, 31, 127
```
Of these 65 are split, three quadratic (17,31,127). There are 68,096 mask/orbit failures, with exactly 48 distinct success menus over 35 translation classes of cubics. The eight classes above are precisely their intersection. In particular the extra stable-base characteristics do not shrink the fixed bank, despite more than doubling the number of failure cases.

## Exact replay (Node.js)

Offsets are actual marked positions, not just arbitrary frequency permutations. The sign at i+a is the cyclically shifted binary mask with complemented wrapped bits; XOR with two more signs gives the cubic mask. Translation of a triple multiplies the polynomial by a unit and possibly a sign, so each 3-subset orbit under translation has a unique representative, the smallest pair of increasing nonzero offsets among its three possible anchors. The 35 classes exhaust all.

```js
const M=16,U=1<<M,I=U-1,B=131072;
const mod=(x,p)=>(x%p+p)%p,pow=(a,b,p)=>{let x=1;for(;b;b=Math.floor(b/2),a=a*a%p)if(b%2)x=x*a%p;return x;};
const prime=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>1;};
const pairs=[];
for(let a=1;a<M;a++)for(let b=a+1;b<M;b++){
 const reps=[[a,b],[M-a,b-a],[M-b,a-b+M]].map(x=>x.sort((a,b)=>a-b).reduce((a,x)=>a*M+x,0));
 if(a*M+b===Math.min(...reps))pairs.push([a,b]);
}
const by={};for(let p=3;p<=B;p+=2)if(prime(p)){let f=1,x=p%32;while(x!==1){x=x*p%32;f++;}if(p**f<=B)(by[f]??=[]).push(p);}
if([1,2,4,8].map(f=>by[f].length).join()!=="756,12,1,1"||pairs.length!==35)throw Error("candidates");
let total=0,failpr=[],cut=new Set(),possible=(1n<<BigInt(pairs.length))-1n;
function check(Z){for(let s=0;s<U;s++)if(Z[s]){
 total++;let v=0n;const sh=a=>(((s>>>a)|(s<<(M-a)))&I)^(I^((1<<(M-a))-1));
 for(let i=0;i<pairs.length;i++){let[a,b]=pairs[i],t=s^sh(a)^sh(b);if(!Z[t])v|=1n<<BigInt(i);}
 if(!v)throw Error("all fail");cut.add(v);possible&=v;
}}
function zeros(W,p){let a=W.reduce((a,w)=>mod(a+w[0],p),0),b=W.reduce((a,w)=>mod(a+w[1],p),0),A=new Uint32Array(U),B=new Uint32Array(U),Z=new Uint8Array(U);for(let s=0;s<U;s++){if(s){let bb=s&-s,i=31-Math.clz32(bb);A[s]=(A[s^bb]+W[i][0])%p;B[s]=(B[s^bb]+W[i][1])%p;}Z[s]=2*A[s]%p===a&&2*B[s]%p===b;}return Z;}
function has(W,p){let a=W.reduce((a,w)=>mod(a+w[0],p),0),b=W.reduce((a,w)=>mod(a+w[1],p),0);a=a*((p+1)/2)%p;b=b*((p+1)/2)%p;const vals=start=>{let arr=[];for(let s=0;s<256;s++){let x=0,y=0;for(let j=0;j<8;j++)if(s>>j&1){x+=W[start+j][0];y+=W[start+j][1];}arr.push(mod(x,p)+p*mod(y,p));}return arr;};const A=new Set(vals(0));return vals(8).some(v=>A.has(mod(a-v%p,p)+p*mod(b-Math.floor(v/p),p)));}
for(let f of [1,2])for(let p of by[f]){
 let D=0;if(f===2){D=2;while(pow(D,(p-1)/2,p)!==p-1)D++;}
 const mul=([a,b],[c,d])=>[mod(a*c+b*d*D,p),mod(a*d+b*c,p)],power=(x,e)=>{let y=[1,0];for(;e;e=Math.floor(e/2),x=mul(x,x))if(e%2)y=mul(y,x);return y;};
 let root;if(f===1){let g=2;while(pow(g,(p-1)/2,p)!==p-1)g++;root=[pow(g,(p-1)/32,p),0];}else {outer:for(let a=0;a<p;a++)for(let b=1;b<p;b++){let x=power([a,b],(p*p-1)/32),t=power(x,16);if(t[0]===p-1&&!t[1]){root=x;break outer;}}if(!root)throw Error(p);}
 if(!has(Array.from({length:M},(_,i)=>power(root,i)),p))continue;failpr.push(p);
 for(let r=1;r<32;r+=2){if(f===2&&r>((r*p)%32))continue;check(zeros(Array.from({length:M},(_,i)=>power(root,i*r%32)),p));}
}
const got=pairs.filter((_,i)=>possible>>BigInt(i)&1n);
if(failpr.length!==68||total!==68096||cut.size!==48||JSON.stringify(got)!=="[[1,7],[1,10],[2,5],[2,6],[2,8],[2,10],[2,12],[2,13]]")throw Error("census");
console.log(failpr,got);
```

## Integer certificate and uniform naming

By the [integral cubic tensor proof](https://github.com/eliottcassidy2000/abstract-structures/blob/db13195f8844b10779ef7e6cf242f77050486f1b/research/lonely-runner-marked-cubic-tensor-exact-integral-certificate.md), for every sign mask and any fixed pair on the list, the two polynomials generate the ideal (S) of R=Z[x]/(x^16+1), S=1+x+⋯+x^15. Indeed each normalized P/S is a unit at 2; the exact census shows they never vanish together at any other maximal ideal. Integer column reduction of the two normalized multiplication matrices expresses 1 in their combined lattice. Undoing normalization gives U F + V C = S in R and then (1−x)U F+(1−x)V C=2. That is an exact independently checkable receipt with just two named tensor entries. A Kleene fixed-point emitter may include its own index without any logical self-reliance: its termination derives from this integer lattice equality and its output is independently verified by multiplication.

## General all-dyadic mask-dependent bound

A related [64-clock orbit-count receipt](https://github.com/eliottcassidy2000/math/blob/52a1e50b24a4e0c84fe07b1c3b81b85197bc4e02/research/lonely-runner-integral-cubic-frame-kleene-replay.md) extends verbatim to all dyadic N=2M. Put Q=F/S and B=M^(M/2)/2^(M−1). Any maximal ideal of R dividing Q has residue cardinality q=p^ord_N(p)≥N+1; let q_min be the smallest such odd residue cardinality over all p. Thus at most floor(log B/log q_min) distinct maximal ideals divide Q. Greedily add one named cubic avoiding each remaining maximal ideal (exists by the all-dyadic theorem). Or avoid factorization: add a cubic whenever its normalized columns strictly reduce the current ideal index; each strict drop is by at least q_min. The compiled bank therefore uses at most 1+floor(log B/log q_min) named entries, O(M), versus the quadratic full bank. At N=32 the bound is 3, improved to 2 by the exact fixed census above. At N=128 the bound is 17, and at N=256 it is 41. This is mask-dependent, not a universal fixed menu.

Three archive draws:
- [Toothpick tournament selectors](https://github.com/eliottcassidy2000/math/blob/009086e7a8ed83c8c9d55cef054cef18ea63371a/research/heraclitus_two_arc_selectors_toothpick_chirality_and_chan_pak_fixtures_20261215.md) classify exactly eight cross-matrix patterns for each opposite pair. The eight cubic *classes* are a different selector count, but both demand marked, physically realizable inputs rather than scalar counts.
- [Zeckendorf named wrap recovery](https://github.com/eliottcassidy2000/math/blob/e655a6867bc6ac66f9df8642d87906df2296c4da/05-knowledge/results/fermat_zeckendorf_named_wrap_recovery_at_activity_two_20261212.md) distinguishes a cycle type from named orientation. Likewise retaining the physical triple matters when reducing by translation, not by arbitrary conjugacy alone.
- [Mordell paired shift degree budget](https://github.com/eliottcassidy2000/math/blob/b33a5dabc3c302767425daa36582f4d7b428a349/research/mordell-two-track-torsion-six-degree-budget.md) uses extra independent phases to lower the atom bound while retaining coefficient restrictions. That is a separate method of pricing a fixed structured selector; no claim that it proves the runner inequality.
