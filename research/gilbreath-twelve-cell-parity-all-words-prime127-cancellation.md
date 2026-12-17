# Prime 127 leaves the entire twelve-cell parity law unchanged from the one-hit formula

On the 7# wheel with at most seven distinct extra primes, the [twelve-cell fold-39 parity law](https://github.com/eliottcassidy2000/math/blob/831b9fc8a14b9d258f74fc2ba8d42e3dfb1b1d84/research/gilbreath-fold39-exact-twelve-cell-parity-run-density.md) extends from all q≥131 to all q≥127. The correction is zero for **every one of the 4096 words**, not only the constant words. The one-hit polynomial uses the actual weight 1/(127−1).

## Proof

The read uses survivor ranks 0 through 51. Watch 59 positive candidate sites. An extra prime ≥137 hits at most one (including the anchor); 131 has only anchor/slot-59 aliases, which are invisible because the remaining primes can remove at most seven earlier slots. Prime 127 can hit two but not three; its two hits together with six single hits still leave 51 sites among the first 59.

Compare the exact special-prime operator against the fictitious one-hit rule, writing E_v for deletion of site v. The correction for an anchor alias is I−E_v; for two positive slots u<v it is (E_u−I)(E_v−I). Both multiply the special-prime weight. For these terms to affect the word, v must be at most 57 for an anchor alias or 58 for two positive slots. The scan leaves three pairs:

| Phase with (u,v)=(1,58) | Next phase with anchor alias v=57 | Full distance between the anchors | Full gap from controlled site to next |
|---:|---:|---:|---:|
| 11 | 12 | 6 | 4 |
| 18 | 19 | 4 | 4 |
| 25 | 26 | 4 | 6 |

Each surviving correction requires all six ordinary reports to hit distinct earlier sites disjoint from u. Otherwise the controlled slot cannot affect the read. For the positive pair, branches lacking u likewise have no response to toggling v. Reanchor at old site 1; the old ordinary mask is now expressed relative to that anchor, with exactly the same physical sites. The controlled slot is the same physical site. In either description, only the last survivor changes when toggling the slot, so only the last output bit can flip. For the first two phase pairs, the last survivor moves by full distance 4, so no bit changes. In the last pair, the last bit flips because the move has full distance 6, but the two pre-flip words coincide: the positive surviving sites agree physically and the old and new anchors differ by full distance 4, so the half-coordinate translation is even. The signed terms cancel for each ordinary mask, with equal product weight. With fewer than six ordinary primes none of the six corrections contributes.

This shares reanchoring with the [one-cell magnitude cancellation](https://github.com/eliottcassidy2000/math/blob/c1eb1763da09c846cae27ddf97d68d1695063c21/research/ramanujan-gilbreath-seven-prime-101-103-mixed-alias-cancels.md), but a tapped-bit equality does not imply equal integer output. Neither result controls runs on actual primes.

~~~js

const gcd=(a,b)=>b?gcd(b,a%b):a;
const W=Array.from({length:209},(_,j)=>j+1).filter(x=>gcd(210,x)===1);
const site=(s,j)=>W[(s+j)%48]+210*Math.floor((s+j)/48)-W[s];
const N=59,K=6,B=4096,M=51,MASK=Array(M+1).fill(0);
for(let i=0;i<12;i++)for(const h of [0,8,32,40])MASK[i+h]|=1<<i;
const C=(n,k)=>{if(k<0||k>n)return 0;let z=1;for(let i=1;i<=k;i++)z=z*(n+1-i)/i;return Math.round(z);};
function hits(s,p){
 const H=Array.from({length:p},()=>[]);for(let j=0;j<=N;j++)H[site(s,j)%p].push(j);
 return H.filter(x=>x.length>1);
}

const live=[];
for(let s=0;s<48;s++)for(const q of [127,131])for(const a of hits(s,q)){
 if(a.length!==2)throw Error("triple");
 const [u,v]=a;if(q===131){if(u!==0||v!==59)throw Error("131");continue;}
 if(v>=(u===0?58:59))continue;
 if(v!==(u===0?57:58)||u>1)throw Error("live type");
 live.push([s,u,v,site(s,1),site(s,v+1)-site(s,v)]);
}
if(String(live)!=="11,1,58,6,4,12,0,57,6,4,18,1,58,4,4,19,0,57,6,4,25,1,58,4,6,26,0,57,8,6")
 throw Error("phase or parity data");
if(Math.max(...W.map((_,s)=>site(s,59)))>=274)throw Error("large-prime collision");
~~~
