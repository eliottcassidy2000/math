# Every erasure horizon for the quartic alias switch

Extend [the four-conflict switch](https://github.com/eliottcassidy2000/math/blob/deb4b6d11e381fd53c96c1d680450f42717969fa/research/gilbreath-quartic-eight-core-four-conflict-alias-switch.md), [one-stop census](https://github.com/eliottcassidy2000/math/blob/452fb5d48fcaed01bce634019652b8c089512b5f/research/gilbreath-quartic-alias-sharp-checkpoint-waiting-times.md) and [two-stop census](https://github.com/eliottcassidy2000/abstract-structures/blob/f4a671cb0698060ccb70c31b1e5fac20dce3dc42/concepts/guarded-computation/gilbreath-quartic-eight-owner-sharp-checkpoint-gaps.md). These are chronological missed stops at *one* intercept, not wrong replies to queries for palette legality across different intercepts.

Q=15015. Let H_r be the least window length guaranteeing r simultaneous wheel stops for every intercept and every starting index; thus H_(e+1) guarantees a stop after e erasures. A setting is maximal: all unrequested owners are aliased. Apply the following rows in order. In each nonempty row, write r=qm+t, 0≤t<m.

| Requests include (first matching row wins) | Settings | Minimum stops m per period | H_r |
| --- | ---: | ---: | --- |
| 66 or −24 | 54 | 1 | rQ |
| 60 or −30 | 18 | 2 | qQ + (0,12012)[t] |
| 68 or −22 | 6 | 2 | qQ + (0,10010)[t] |
| 62 or −28 | 2 | 4 | qQ + (0,7007,10010,13013)[t] |
| Nothing | 1 | 13 | 1155r |

For example exactly one erasure gives 2310,10010,15015,30030 respectively for 1,2,24,54 settings, as already independently found. **Two erasures** give 3465,13013,25025,27027,45045 for 1,2,6,18,54 settings. The table covers arbitrarily many erasures.

## Why the finite base proves the infinite law

Each intercept has a nonempty periodic hit set, so the exact H_t is the largest forward distance from a hit to the t-th following hit, including cyclic_wraps. Every full lap adds at least m hits, so H_(qm+t)≤qQ+H_t. The finite replay computes m and, for every 0<t<m in the nonempty rows, finds an extremizing t-gap at an intercept with **exactly m hits per lap**. Extend that gap by q laps for equality. The t=0 case needs only one intercept attaining m. For the empty request set the maximum 1-gap is 1155, and intercept 13 has all successive gaps 1155, so all r follow directly.

An additional exact count: with k compatible requests there are 104−22k shift residues. Each singleton removes 24 shifts from the empty bank and adds two. For compatible owners the deletion sets are disjoint and each rescue shift covers every new offset except the owner's opposite. Thus at *every intercept*, the number of stops is the base count plus the sum of individual changes, even though the gaps themselves are not additive. This also holds in any fixed window: each allowed shift is replaced by its chronological preimage under f(j)+beta.

For an independent small check of the shift exchanges: the only all-base CRT phases modulo 1155 are 649,784; 12,1032; 85,1105; 333,468. In each pair, each opposing request loses all but one mod-13 digit on both phases, different for the two opposing requests. The singleton rescue phases (mod 1155, mod-13 digit) in the order 60,62,66,68,−30,−28,−24,−22 are
(619/754,0), (1002/1137,11), (55/1075,7), (303/438,5),
(679/814,9), (42/1062,7), (115/1135,3), (363/498,1).
All these claims are directly checked by the A and B bit masks of the joint-switch proof.

This is strictly a finite modular wheel theorem, not a statement that any of the runs are realized by actual primes or a bound at the Gilbreath wall.

## Replay (JavaScript)

```js
const replay=()=>{
const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13],Q=15015;
const norm=x=>((x%Q)+Q)%Q;
const shifts=[];
for(let s=0;s<Q;s++){
 if(!D.every(d=>P.some(p=>(s+d)%p===0)))continue;
 const A=D.reduce((m,d,i)=>m|(P.slice(0,4).some(p=>(s+d)%p===0)?1<<i:0),0);
 const B=N.reduce((m,d,i)=>m|(P.some(p=>(s+d)%p===0)?1<<i:0),0);
 shifts.push([s,A,B]);
}
const f=Array.from({length:Q},(_,j)=>norm(norm(j*j)**2+3*j));
const rows=[];
for(let e=0;e<256;e++){
 if((e>>4)&(e&15))continue;
 const banks=shifts.filter(([s,a,b])=>(a&(255^e))===(255^e)&&(b&e)===e).map(x=>x[0]);
 const hits=Array.from({length:Q},()=>[]); 
 for(let j=0;j<Q;j++)for(const s of banks)hits[norm(s-f[j])].push(j);
 const H=new Array(3).fill(0), wit=[];let m=Q, lowest=0;
 for(let b=0;b<Q;b++){const A=hits[b],n=A.length;if(n<m){m=n;lowest=b;}
 for(let r=1;r<=3;r++)for(let i=0;i<n;i++){
   const k=i+r,j=A[k%n]+Q*Math.floor(k/n),h=j-A[i];
   if(h>H[r-1]){H[r-1]=h;wit[r-1]=[b,A[i],j];}
 }}
 const k=Array.from({length:8},(_,i)=>i).filter(i=>e&(1<<i)).length;
 const type=!e?0:e&68?4:e&17?3:e&136?2:1;
 const expected=[[13,1155,2310,3465],[4,7007,10010,13013],[2,10010,15015,25025],[2,12012,15015,27027],[1,15015,30030,45045]][type];
 if(banks.length!==104-22*k||[m,...H].some((v,i)=>v!==expected[i]))throw Error("row "+e);
 if(e)for(let t=1;t<m;t++)if(hits[wit[t-1][0]].length!==m)throw Error("lap witness");
 if(!e&&hits[13].some((x,i,A)=>((A[(i+1)%13]-x+Q)%Q)!==1155))throw Error("equally spaced");
 rows.push([e,banks.length,m,lowest,H,wit]);
}
if(rows.length!==81)throw Error('palette count');
return rows;
};
replay();
```
