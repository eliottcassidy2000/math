# Exact fault budgets for the two controlling cuts of the whole eight-million row

[Euler's full row-174 certificate](https://github.com/eliottcassidy2000/math/blob/1f3ef71e153647e20ebe9a01cb79a8b83ffb5f88/research/euler-eight-million-two-interval-bits-sharp-row174.md) fixes two physical cuts, at 5417988 and 6957867, with the seven base prime tests unchanged. Their displacements are each either 0 or −2 half-gap units. The whole row matches precisely when both are zero: the two local diagrams show all bad options at their respective cuts; all other cells are already fixed. The two pure adjacent swaps and their joint swap are actual bad witness tapes. Thus for lower bounds the actual and three bad tapes realize exactly the four states (0,0),(1,0),(0,1),(1,1).

For t silently wrong answers and e announced erasures, with distinct interval queries and adequate neutral anchors, the sharp adaptive attempt budgets are:

| Reports | t=0 | t≥1, e=0 | t≥1, e≥1 |
|---|---:|---:|---:|
| yes/no interval bits | e+2 | 3t+2 | 3t+2+e |
| full exact interval sums | e+2 | **3t+1** | 3t+2+e |

For fixed distinct intervals, put D=2t+e+1. The sharp budget is \(\max(2,2D-1)\) for both output alphabets. The results apply even to arbitrary interval endpoints in the lower bounds, and the upper bounds decide row equality for **every legal tape** in the final-prefix fixture.

## Why there are only three informative instruments on the witnesses

An interval touches neither marked cut, just one, or both. Its exact deviation from reference is consequently constant, a single bit in units of 2, or the signed difference of the bits. The signed difference comparison is a **unique physical interval**. As a yes/no instrument it can give XOR, test only one of the two nonzero signs, or be constant. Testing one sign distinguishes only one of the singleton bad states. The proof below separately allows that instrument, so it covers arbitrary binary encodings of one physical interval's sum.

For fixed banks the three pairwise comparisons between the actual tape and each bad tape require D differences. Let x and y count singleton-query incidences and let c≤1 record whether the cross query is present. Then x+c≥D, y+c≥D and x+y≥D. This gives the lower bound. With neutral anchors, the two singleton types really read the bits, and the cross exact difference or its XOR separates each singleton bad tape from zero. For D≥2 use D−1 of each singleton type and the cross query; for D=1 use one of each singleton type.

## Adaptive binary lower bound

It suffices first to prove the claim without erasures. While no singleton type has yet accumulated t+1 zero answers, answer zero on singleton types. If the one cross query is XOR and arrives during this phase, answer nonzero; the true tape spends one lie, but both singleton bad tapes spend none. When a singleton type reaches t+1 zero answers, use the **other** singleton bad tape as the rival. It still has its full t lies and the true tape's remaining allowance is at least t−1. Counting earlier probes of the other type, this pair needs at least 2t further distinguishing reports in total after excluding the cross query, so the count including the earlier cross is at least (t+1)+1+2t. If no cross has yet appeared, both surviving tapes have t lies on a common earlier transcript except for the previous zero checks of the other type. They require 2t+1 distinguishing reports altogether there, giving (t+1)+(2t+1).

If the cross tests just one singleton, answer reference. That singleton now has one lie charged and the other has zero. Continue answering zero on the direct probes **until the first singleton becomes impossible**. If the charged singleton dies first, its direct type has t zero reports and the surviving rival has no charge on the cross. Distinguishing that rival costs at least 2t+1 direct reports of its type in total. Including the cross, the budget is at least t+1+(2t+1). If the uncharged singleton dies first, its direct type has t+1 zero reports and the rival has one charge on the cross, requiring 2t direct reports of the other type. Including the cross again gives 3t+2. This also handles immediate elimination at the cross if the charged singleton had already acquired t zero reports. A constant cross supplies no information and cannot improve the bound. Erase the first e attempts to add e to the lower bound.

For a matching upper bound, use only singleton checks. Ask the first bit until there have been t+1 reported zeros, or until the true tape becomes impossible (then reject). If u reported ones occurred during this stage, the true tape and any remaining bad rival both have at most t−u lies left, and all remaining bad rivals have their second bit equal to one. Distinguish the second bit in 2(t−u)+1 received attempts. The total is at most 3t+2, plus any announced erasures.

## The exact cross report saves one only if it survives

For a lower bound without erasures, give true-reference answers until one singleton type has t zeros, whether or not the cross is asked. Choose the other singleton as a rival. If the cross has already been used, that rival has spent one lie on the reference cross report; the true tape has spent none. Together they need 2t distinguishing direct reports counting those already made of the other type. Thus the t first-type reports, one cross, and 2t across the other type require 3t+1. If the cross has not been used, the rival has not spent a lie outside the prior other-type answers, and 2t+1 distinguishing reports including any future cross suffice for the same lower bound. Two-state lower bounds here follow by allocating contradictory reports until the two lie budgets are exhausted.

To attain 3t+1, ask the exact cross first.
* If it returns zero, both singleton rivals have spent one lie. Ask x until it has t zero reports, rejecting if the true tape becomes impossible. That kills rival 10. If u ones occurred, rival 01 has spent 1+u lies, rival 11 has spent t, and the true tape has spent u. All surviving rivals have y=1. Their worst remaining budget together with the true tape needs at most 2t−2u received y reports when u<t, and at most one when u=t. In either case the total is ≤3t+1 (if u=t, the first phase has 2t reports and the cross plus the y check give 2t+2≤3t+1).
* If the cross favors 10, the true tape, 01, and 11 have spent one lie. Ask y until t zeros, killing 01 and 11. If u ones occurred, true and remaining rival 10 have spent 1+u and u, respectively. At most 2t−2u x reports suffice. Reverse x,y if the cross favors 01. An integer answer outside the three truthful classes spends a lie for everyone and is no harder than one of these two branches.

With one available erasure the adversary erases the cross if it is used early. If not yet used by the time some singleton type reaches t+1 honest zeros, choose the other singleton as rival and spend the erasure on a later distinguishing report. The two rival tapes then need 2t+1 successful distinguishing reports in total outside the t+1 first-type reports. In either case at least 3t+3 attempts are needed. Burn e−1 extra erasures at the start for the general lower bound. The binary upper bound works without using the cross. With no lies, use two surviving singleton answers and add the erased attempts.

## Physical capacity and finite audit

The first 4,096 bands already give **3,191** forced neutral cut layers, including the initial cut. This follows from the forward position scan from 3 and needs no exact gap observations (sieve the actual prime tape to build the input bands). Hence all the displayed rules apply on the actual fixture, for example for 2t+e+1≤3191, without rereading any interval. The bound is conservative; the arguments apply whenever enough distinct neutral anchors are available. In an adaptive branch use new neutral anchors for successive checks of the same marked cut. The two marked cuts are far past these neutral anchors, so all probes are distinct by their physical endpoint pairs.

The small finite minimax monitor independently confirms the two output alphabets for t=0 through 7 and e=0 through 4.

```js
const binary = ()=>{
const C=[[0,1,0,1],[0,0,1,1],[0,1,1,0],[0,1,0,0],[0,0,1,0]];
function opt(L,E){for(let D=0;D<=40;D++){const cache=new Map();
function w(v,e,c,t){
 if(v[0]>L||v.slice(1).every(z=>z>L))return true;if(!t)return false;
 for(let i=1;i<4;i++)if(v[i]<=L&&t<2*L-v[0]-v[i]+e+1)return false;
 const key=[v,e,c,t].join();if(cache.has(key))return cache.get(key);
 let z=false;for(let k=0;k<2+3*c;k++){let u=k>=2?0:c;if((!e||w(v,e-1,u,t-1))&&[0,1].every(r=>w(v.map((a,j)=>Math.min(L+1,a+(r!==C[k][j]))),e,u,t-1))){z=true;break;}}
 cache.set(key,z);return z;
}
if(w([0,0,0,0],E,1,D))return D;
}return null;}
return Array.from({length:8},(_,l)=>[l,[0,1,2,3,4].map(e=>opt(l,e))]);
};
const exact = ()=>{
const C=[[0,1,0,1],[0,0,1,1],[0,1,2,0]];
function opt(L,E){for(let D=0;D<=40;D++){const cache=new Map();
function w(v,e,c,t){
 if(v[0]>L||v.slice(1).every(z=>z>L))return true;if(!t)return false;
 for(let i=1;i<4;i++)if(v[i]<=L&&t<2*L-v[0]-v[i]+e+1)return false;
 const key=[v,e,c,t].join();if(cache.has(key))return cache.get(key);
 let z=false;for(let k=0;k<2+c;k++){let u=k===2?0:c;if((!e||w(v,e-1,u,t-1))&&(k===2?[0,1,2,3]:[0,1,3]).every(r=>w(v.map((a,j)=>Math.min(L+1,a+(r!==C[k][j]))),e,u,t-1))){z=true;break;}}
 cache.set(key,z);return z;
}
if(w([0,0,0,0],E,1,D))return D;
}return null;}
return Array.from({length:8},(_,l)=>[l,[0,1,2,3,4].map(e=>opt(l,e))]);
};
for(const [l,ar] of binary())if(ar.some((d,e)=>d!==(l?3*l+2+e:2+e)))throw Error('binary');
for(const [l,ar] of exact())if(ar.some((d,e)=>d!==(l?3*l+1+e+(e>0?1:0):2+e)))throw Error('exact');
```
