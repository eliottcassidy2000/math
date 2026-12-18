# Two primes alone force every synchronized reset on the four periodic hub tapes

The [Mertens law for separate resets](https://github.com/eliottcassidy2000/math/blob/c5cc9602fbeee3c88bc795ef6d604477f7756199/research/gilbreath-periodic-hub-phase-reset-mertens-law.md) counts each prime's individually optimal reset events. The [phase-reset seam audit](https://github.com/eliottcassidy2000/math/blob/d101338bcaa4c4e3e8c99b69c82172abff35ebb7/research/riemann-gilbreath-short-overlap-phase-resets-and-periodic-witness-cost.md) instead counts how many primes a specified seam must reset. Consider a third quantity: the number of **shared reset instants**, where an instant permits any number of primes to reset together and no reset means the entire vector of absolute phases stays fixed.

**On all four named tapes, each of 283 and 389 alone forbids carrying its phase through any seam.** They are the only primes with this simultaneous four-tape universality. Each is individually permissive on every named window. Consequently the exact shared reset rates per physical return on the two density witnesses and both depth-ten tapes are respectively 3/8, 5/14, 1/6 and 1/6. Keeping just these two primes makes the certificate robust to losing either one. This is not a lower bound for other tapes with the same gap pattern.

| Named tape | Seam types | Primes forcing at least one seam | Primes forcing every seam |
|---|---:|---:|---:|
| Depth 8, period 16 | 6 | 29 | 11 |
| Depth 9, period 14 | 5 | 27 | 12 |
| Depth 10, original period 6 | 1 | 48 | 48 |
| Depth 10, improved period 6 | 1 | 38 | 38 |

For each tape, a prime is eligible if no individual selected window hits all residues. A seam blocks a common absolute phase exactly when the union of its two endpoint sets hits every residue. In these tapes the windows overlap, so adjacent selected starts at gap g give precisely a physical interval of m+g returns. Every eligible prime beyond the largest endpoint count cannot block any seam and need not be checked. Division of offsets by six is allowed for p>3; at 2 and 3 the undivided offsets are all zero modulo p and these primes impose no seam restriction. Taking phase vectors separately at every named window attains the upper bound because each eligible prime permits that individual window; for any finite bank these local choices are compatible by CRT. The one-prime lower bound counts every boundary, not just on average. Thus the rate is a different normalization from the divergent sum of separate prime rates.

## Replay

Use O from the [standalone compiler](https://github.com/eliottcassidy2000/abstract-structures/blob/b31ed421b7d910dcf2a7f77e8bfc9926ba537ee2/abstract-concepts/gilbreath-periodic-hub-optimal-two-word-alphabet.md). The tapes are the [depth-eight and nine packing witnesses](https://github.com/eliottcassidy2000/math/blob/9c49adda362c61a793c15657eff560b747bae533/research/gilbreath-hub-exact-depth-eight-nine-packing-densities.md), the [original depth-ten witness](https://github.com/eliottcassidy2000/math/blob/9e5ea9fe950aaf8fb4631700fb47a7c74bb7ebd1/research/riemann-gilbreath-tight-spacing-runs-and-density.md), and the [improved depth-ten witness](https://github.com/eliottcassidy2000/math/blob/3ca395b417b5944b7947aad4b4aa79aef22541e3/research/riemann-gilbreath-period-six-optimal-phase-reset-budget.md).

```js

const Z=[
[8,[38,101,37,75,61,16,92,64,56,100,56,27,92,40,87,25],[0,2,4,8,10,13]],
[9,[47,102,41,66,3,65,75,38,30,41,102,15,71,3],[0,2,4,7,9]],
[10,[17,3,15,102,40,72],[0]],
[10,[29,39,17,31,77,75],[0]]
];
function z([m,V,S]){
 const q=V.length,gaps=S.map((x,i)=>(S[i+1]??q+S[0])-x);
 const words=(g,l)=>[...new Set(Array.from({length:l},(_,j)=>O[V[(g+j)%q]].map(o=>o/6+10010*j)).flat())];
 const R=S.map(x=>words(x,m)),U=S.map((x,i)=>words(x,m+gaps[i]));
 const P=[], B=[], cls=new Map();
 for(let p=2;p<=Math.max(...U.map(v=>v.length));p++)if(P.every(k=>p%k)){P.push(p);if(p<=3)continue;
  const fail=v=>v.length>=p&&new Set(v.map(x=>x%p)).size===p;
  if(R.some(fail))continue;
  const mask=U.reduce((b,v,i)=>b|(fail(v)?1<<i:0),0);
  if(mask){B.push([p,mask]);cls.set(mask,(cls.get(mask)??0)+1);}
 }
 const full=(1<<S.length)-1,depth=Array(full+1).fill(99),C=Array(full+1).fill(0),w=Array(full+1);
 depth[0]=0;C[0]=1;w[0]=[];
 for(const [p,b] of B)for(let a=full;a>=0;a--)if(a!==(a|b)&&depth[a]<99){
  const k=a|b,h=depth[a]+1;if(h<depth[k]){depth[k]=h;C[k]=0;w[k]=[...w[a],p];}
  if(h===depth[k])C[k]+=C[a];
 }
 return {m,q,S,gaps,B:B.length,full:depth[full],count:C[full],w:w[full],universal:B.filter(([,b])=>b===full).map(([p])=>p),classes:[...cls].sort(([a],[b])=>a-b)};
}

const R=Z.map(z);
const common=R[0].universal.filter(p=>R.every(a=>a.universal.includes(p)));
if(common.join()!=="283,389"||
 JSON.stringify(R.map(a=>[a.B,a.universal.length]))!=="[[29,11],[27,12],[48,48],[38,38]]")
 throw Error("synchronized seam census");
console.log(R,common);
```

The calculation is on periodic modular endpoint witnesses. It does not establish a consecutive-prime run or the Gilbreath wall.
