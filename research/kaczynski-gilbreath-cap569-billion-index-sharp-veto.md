# A billion-index exact composite veto for the fixed cap-569 Gilbreath bank

Use [Shannon's 40-fresh fixed-phase cap-569 bank](https://github.com/eliottcassidy2000/math/commit/b8b9464cfb1d9c52bf96307f2302c1ecaa5111d2), which covers the 162-transition half-gap tape with 163 marked prime sites. The CRT progression is literal and fixed: starting odd candidate x+Mk with k>=0, where x and M are the initial representative and modulus in the cited proof. Every desired site is x+Mk+2s for the named mark s. We test ONLY this progression, not other phase banks, not Dickson realization.

**Exact finite result:** all first 1,000,000,000 starting indices are killed by an unused prime at most 487. The least possible largest veto prime for each indicated prefix is:

| Number of indices | Sharp cap | Last surviving index before that cap | Killed mark s |
|---:|---:|---:|---:|
| 1,000,000 | 373 | 90,967 | 70 |
| 10,000,000 | 463 | 5,105,191 | 784 |
| 100,000,000 | 463 | 5,105,191 | 784 |
| 1,000,000,000 | 487 | 345,439,261 | 334 |

At each cap exactly one index has that first killing prime, which also proves sharpness. All candidate numbers are far larger than the veto primes. Thus these finite prefixes are ruled out unconditionally for actual simultaneous primality, regardless of the conjectural attainment elsewhere.

Two independent scans give the same result: first sieving every index with the first unused prime 131, then using the combined exact 131×137×157 wheel. The combined wheel has length 2,817,679, with 56,202 live residues; exactly 19,946,196 live indices below one billion survive the three-prime wheel and enter the remaining scan. The replay below is the latter. No generated prime candidates of unbounded size are assumed random.

```js
const g=[9,13,9,8,1,11,1,2,3,13,9,2,1,5,9,10,9,5,1,8,1,11,1,5,12,13,12,5,1,11,10,11,7,11,1,11,7,3,2,3,13,9,8,7,11,1,11,7,6,5,1,5,4,5,9,13,12,2,6,13,12,2,6,7,8,1,5,1,2,3,7,11,4,11,10,9,2,6,10,9,8,1,5,9,10,11,1,11,7,3,2,3,7,11,1,11,7,3,2,1,11,1,2,1,11,1,8,1,11,7,8,7,11,1,8,1,11,1,2,6,10,9,2,9,10,9,5,1,11,10,9,2,9,10,9,2,9,10,9,2,9,10,11,7,3,2,1,11,4,11,1,2,3,7,11,4,11,12,13,9,5,12];
const sm=[[3,2],[5,3],[7,6],[11,1],[13,10],[17,16],[19,10],[23,7],[29,18],[31,7],[37,34],[41,1],[47,3],[61,14],[43,23],[53,49],[59,30],[67,18],[71,4],[73,7],[79,12],[83,21],[89,61]], fresh=[[97,83],[101,56],[103,95],[107,64],[109,95],[113,60],[127,25],[139,15],[151,72],[167,58],[181,19],[199,83],[211,117],[229,112],[241,94],[251,43],[197,151],[277,175],[311,24],[379,156],[271,21],[409,312],[179,178],[557,235],[569,376],[233,126],[163,10],[491,196],[283,27],[349,188],[191,83],[499,46],[313,234],[281,133],[149,97],[269,208],[293,61],[353,291],[563,37],[331,215]];
const S=[0];for(let d of g)S.push(S.at(-1)+d);
let x=1n,M=2n;for(let [p,a] of [...sm,...fresh]){
 let P=BigInt(p),k=0n;while((x+M*k+2n*BigInt(a))%P!==0n)k++;
 x+=M*k;M*=P
}
if(x!==206331784762442341926017536148144165567353107650345513997307981772973726686022181793308698176906580601745193908463678524463845639n||M!==714619623804385813937478886567756433293493689743803541847070935039994189631686424976817833494723311182768169928856605029115298590n)throw Error("CRT");
let used=new Set([...sm,...fresh].map(a=>a[0])),rows=[];
for(let p=3;p<=487;p+=2){
 if(used.has(p))continue;let prime=true;
 for(let d=3;d*d<=p;d+=2)if(p%d===0){prime=false;break}
 if(!prime)continue;
 let a=Number(x%BigInt(p)),b=Number(M%BigInt(p)),bad=new Uint8Array(p);
 for(let i=0;i<p;i++)if(S.some(s=>(a+b*i+2*s)%p===0))bad[i]=1;
 rows.push({p,bad})
}
if(rows.slice(0,3).map(o=>o.p).join()!=="131,137,157")throw Error("wheel");
let wheel=rows[0].p*rows[1].p*rows[2].p,good=[];
for(let i=0;i<wheel;i++)if(rows.slice(0,3).every(o=>!o.bad[i%o.p]))good.push(i);
let caps=[1e6,1e7,1e8,1e9],R=caps.map(K=>({K,p:157,k:0,n:0})),candidates=0;
for(let i=0;i<1e9;i+=wheel)for(let j of good){
 let k=i+j;if(k>=1e9)break;candidates++;
 let h=3;while(h<rows.length&&!rows[h].bad[k%rows[h].p])h++;
 if(h===rows.length)throw Error("survivor");
 for(let s of R)if(k<s.K){let p=rows[h].p;
  if(p>s.p){s.p=p;s.k=k;s.n=1}else if(p===s.p)s.n++;
 }
}
if(wheel!==2817679||good.length!==56202||candidates!==19946196||
 R.map(s=>[s.p,s.k,s.n].join(",")).join(";")!=="373,90967,1;463,5105191,1;463,5105191,1;487,345439261,1")throw Error("counts");
```

Archive splices:
- [Pisano phase left out of the prime wheel](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/05-knowledge/results/pisano_wheel_phase_gap_and_balance_20261209/README.md) distinguishes candidate counts from physical phase order; here we sieve the actual start index in its named CRT progression.
- [Ogg levels and square-sum graph](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/05-knowledge/results/monster_levels_square_sum_7_21_20261022.md) separates nested level filtrations from a scalar census; here the increasing veto-prime cap gives a nested filtration with named last witnesses.
- [Fermat phase raw-slot obstruction](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/research/fermat_phase_19_product_relaxation_and_raw_slot_obstruction_20261214.md) distinguishes relaxed abstract query cost from actual allowed slots. Here each row is a genuine prime divisor of an actual marked integer, not an arbitrary exclusion query.

This fixed cap bank is distinct from the [fixed-phase minimum product bank at cap809](https://github.com/eliottcassidy2000/math/commit/72428f5296d4a59f4854a757c527e47a87d81279); no transfer of the finite veto result between them is claimed.
