# Two genuine consecutive-prime realizations of the cap-18 six-gap packet

The [earlier consecutive scan](https://github.com/eliottcassidy2000/math/blob/d3aef8642347298e7fa2b15337c7a84cebc7c28c/research/weil-gilbreath-cap-eighteen-consecutive-prime-prefix.md) found no match through 100 million. The [sixth-gap CRT certificates](https://github.com/eliottcassidy2000/math/blob/698fc6d7af3f2507e29af547c4ac7d20afe9d970/research/gilbreath-sixth-gap-sharp-divisor-cutoffs.md) and the [full six-gap covers](https://github.com/eliottcassidy2000/math/blob/333a4a88d4a4ce965a1d69cd60c6f3d4712836e8/research/ramanujan-gilbreath-all-six-gap-sharp-cover.md) do not require the marked endpoints to be prime. Here are genuine seven-term runs of consecutive primes, for both observed shifts:

| Shift | Consecutive primes | Largest least prime factor of any skipped integer |
|---|---|---:|
| 3 | 281795713, 281795719, 281795729, 281795749, 281795771, 281795777, 281795819 | 859 |
| 6 | 188748799, 188748811, 188748827, 188748853, 188748881, 188748893, 188748941 | 3169 |

The six gaps are twice respectively (3,5,10,11,3,21) and (6,8,13,14,6,24), as required. After one absolute difference of the gap row both windows give the identical marked row (4,10,2,16,36). Thus their distinction is physical but is forgotten *exactly* by the second prime-difference row for this block; it is not just a collision of its parity shadow. The window ends at 4, away from the original Gilbreath wall at 2, so this is not a counterexample to Gilbreath. This rules out the proposed route of excluding this local six-gap pattern on all consecutive primes. It does not verify an arbitrarily long tail, a global bound on prime gaps, or a uniform prime-row run estimate.

The sieve was only for discovery. This short independent trial-division certificate checks every integer in both closed intervals, not just the named endpoints:

```js
function least(n){
 if(n%2===0)return 2;
 for(let d=3;d*d<=n;d+=2)if(n%d===0)return d;
 return 0;
}
for(const [a,s,M] of [[3,281795713,859],[6,188748799,3169]]){
 const E=[0];
 for(const b of [0,2,7,8,0,18])E.push(E.at(-1)+2*(a+b));
 let m=0;
 for(let x=0;x<=E.at(-1);x++){
  const d=least(s+x);
  if((d===0)!==E.includes(x))throw Error([a,x,d]);
  m=Math.max(m,d);
 }
 if(m!==M)throw Error([a,m]);
}
```

## Finite census at these two shifts

A separate segmented sieve over all starts above 5 through 500,000,000 finds exactly one match per shift: the two rows in the table, in particular the first for each of those fixed shifts. Neither match extends with the next prescribed half-gap a. This statement fixes a in {3,6}; it is not a census of all possible translations. Both tuples force start 1 modulo 3, as is verified directly by reducing the seven offsets modulo 3. The segments include right padding so no boundary can hide an intervening prime.

```js
function scan(limit){
 const W=2000000,out={3:{first:[],count:[]},6:{first:[],count:[]}};
 const E={3:[0,3,8,18,29,32,53],6:[0,6,14,27,41,47,71]};
 let P=[];for(let p=3;p*p<=limit+1000;p+=2)if(!P.some(q=>q*q<=p&&p%q===0))P.push(p);
 for(let l=7;l<=limit;l+=W){
  const N=(W>>1)+300,S=new Uint8Array(N);
  for(let p of P){let s=Math.max(p*p,l+(p-l%p)%p);if(s%2===0)s+=p;for(let j=(s-l)/2;j<N;j+=p)S[j]=1;}
  for(let z=((1-l%3+3)*2%3);z<W/2&&l+2*z<=limit;z+=3)if(!S[z]){
   for(let a of [3,6]){let e=E[a];if(e.some(d=>S[z+d]))continue;
    let j=1,k=1;
    for(;j<=e[6];j++)if(!S[z+j]){if(j!==e[k])break;k++;}
    if(j<=e[6])continue;
    let r=6;
    for(let v=e[6]+1;v<=e[6]+6*a;v++)if(!S[z+v]){if(v!==e[6]+(r-5)*a)break;r++;}
    let h=out[a];for(let m=6;m<=r;m++){h.first[m]??=l+2*z;h.count[m]=(h.count[m]??0)+1;}
   }
  }
 }
 return out;
}
const t=scan(500000000);
if(t[3].first[6]!==281795713||t[6].first[6]!==188748799||
   t[3].count[6]!==1||t[6].count[6]!==1||t[3].count[7]||t[6].count[7])
 throw Error(JSON.stringify(t));
```
