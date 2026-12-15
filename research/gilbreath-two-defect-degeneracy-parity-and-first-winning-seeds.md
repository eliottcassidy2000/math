# Two-defect Gilbreath model: which quadratic chart can degenerate?

In the [flat two-defect residue model](https://github.com/eliottcassidy2000/math/blob/7b0ea4a6c94be676545b38544ba3fb9dfda6fa3a/research/gilbreath-two-periodic-defects-exact-and-analytic.md), **a short-chart-degenerate seed first strictly beats both other types at q=373**. Its clean run has 11,437 input residues, versus 10,073 with neither chart degenerate and 8,770 with the long chart degenerate. It ties the nondegenerate maximum first at q=281 (also at q=293). The prime scan covers every q from 5 through 401. “Degenerate” here means the numerator vanishes at the zero-drift phase in the polynomial extension of that chart, so the reciprocal term of its ordinary zero-block map disappears.

## Parity determines the only viable degeneracy

Use defects at ell−1 and q−1, with 1≤ell≤(q−1)/2, and normalized zero increment. At phase j and block k, the residue is

    x + b(j) + k(2ell−4j),  b(j)=binom(j,2)−2 max(0,j−ell).

Use short chart j in [0,ell−1], long chart j in [ell,q−1]. The zero-drift phase z=ell/2 mod q has ordinary representative ell/2 for even ell, and (ell+q)/2 for odd ell. These lie in the short and long chart respectively. Thus the seed degenerating the chart containing z makes every block zero at z: its clean length is at most q−1. Only the other chart can degenerate among the nonexceptional seeds. The two extrapolated degeneracy seeds are −binom(z,2) (short) and −binom(z,2)+2(z−ell) (long); they differ because ell≠0 in the field. Consequently all degenerate seeds capable of a long run can be searched in O(q²) total across separations, exactly one seed per separation, although enumerating the nondegenerate seeds still costs O(q³). The [independent normal form](https://github.com/eliottcassidy2000/math/commit/bd9c9f6a8e40a8f991c266b082ae9fdbe8c42313) finds the unrestricted ceiling; this partitions that same search.

For even ell and viable long degeneracy, set w=j−ell/2, u=8k−ell+5. The long-chart zero set is exactly the phase complement of I=[−ell/2,ell/2−1] in u. There is **no extra exceptional point** outside I, since w=0 lies in I. Inside I, ordinary short phases also remove precisely the values u=w+4−2ell/w that lie in I, with w≠0. These identities follow by substituting each quadratic into the zero relation and dividing by w. The complete clean blocks therefore form a step-eight progression contained in that punched interval. If 8(J−1)<q/2 for J complete blocks, its containing circular arc and I have just one intersection interval covering the progression, hence J≤1+floor((ell−1)/8). The small-width condition holds eventually under the published O(q^(3/4)) bound for J. This is a finite improvement in the spacing cut, not a different asymptotic exponent.

For odd ell and viable short degeneracy the long chart remains nondegenerate and has length >q/2. Thus the existing rectangular estimate gives O(q^(3/2)) input length for this type asymptotically, despite its early finite wins.

## Exact search

Give each ordinary phase its unique zero block. The gap between consecutive occupied blocks uses the last zero in the first block and the first zero in the next, including wrap. Interior gaps within a block are shorter than q, whereas there are at most q−1 ordinary zeros in q² positions, so some circular gap exceeds q. This certifies each retained seed's maximum. A zero-drift seed has a zero every q positions and cannot beat the global maximum; these seeds are excluded from all three table columns to keep the types disjoint and the comparison honest.

| q | Neither | Short degenerate | Long degenerate |
|---:|---:|---:|---:|
| 23 | 213 | 98 | 41 |
| 61 | 816 | 490 | 283 |
| 101 | 2077 | 918 | 770 |
| 127 | 2718 | 1539 | 1087 |
| 251 | 4814 | 4304 | 3565 |
| 281 | 6522 | 6522 | 4920 |
| 293 | 5933 | 5933 | 5124 |
| 373 | 10073 | 11437 | 8770 |
| 383 | 10712 | 11346 | 7737 |
| 401 | 9517 | 12277 | 7369 |

At q=373 the short-degenerate witness has ell=127, x=207, start=104567 in the normalized recurrence (zero-based). The replay checks both bounding zeros and every clean input in each class's winning run. The result concerns a finite field, **not** realization on consecutive primes and not the prime-2 wall.

## Three archive transfers

- [Rooted reflection-shell return recursions](https://github.com/eliottcassidy2000/math/commit/4845f78b7a9333762974ce6f9b662953ec8ddc84): the frame includes the distinguished return phase; unmarked reflection would miss whether z belongs to the short chart.
- [Logic monodromy and the Terras matrix transpose audit](https://github.com/eliottcassidy2000/math/commit/42355324c47dfd5a1c5cb027c20184831784f050): reversing a matrix action can invert transport. Here it is the forward map k→8k−ell+5 that sets clean-block spacing, not its inverse or the unordered zero count.
- [Leech-wall reflection and the second shell](https://github.com/eliottcassidy2000/math/commit/7d841d54fa7a3a70856cb081b88494a88cfca6dd): check the candidate geometric exclusion against actual occupancy; the complement I is only the first test before the reciprocal image punches it. The lattices themselves are not identified.

## Reproduction

```js
function scan(q){
 const inv=new Int32Array(q), M=x=>(x%q+q)%q; inv[1]=1; for(let a=2;a<q;a++)inv[a]=M(-Math.floor(q/a)*inv[q%a]);
 const f=new Int32Array(q), l=new Int32Array(q), b=new Int32Array(q), d=new Int32Array(q);
 const best=[null,null,null];
 for(let ell=1;ell<=(q-1)/2;ell++){
   const z=ell*inv[2]%q,c=z*(z-1)*inv[2]%q, xs=M(-c), xl=M(-c+2*(z-ell));
   for(let j=0;j<q;j++){b[j]=M(j*(j-1)*inv[2]-2*Math.max(0,j-ell));d[j]=inv[M(2*ell-4*j)];}
   for(let x=0;x<q;x++){
     const T=x===xs?1:x===xl?2:0;
     if(x+b[z]===0||x+b[z]===q)continue;
     f.fill(-1);
     for(let j=0;j<q;j++){if(j===z)continue;
       let a=q-x-b[j];if(a<0)a+=q; const k=a*d[j]%q;
       if(f[k]<0)f[k]=j;l[k]=j;}
     let first=-1,prev=-1,max=-1,start=-1;
     for(let k=0;k<q;k++){if(f[k]<0)continue;const h=k*q+f[k];
       if(first<0)first=h;else if(h-prev-1>max){max=h-prev-1;start=prev+1;}prev=k*q+l[k];}
     if(first+q*q-prev-1>max){max=first+q*q-prev-1;start=prev+1;}
     if(!best[T]||max>best[T].len)best[T]={q,len:max,ell,x,start};
   }
 }
 for(const u of best){if(!u)continue;let r=u.x,v=0;for(let i=0;i<=u.start+u.len;i++){
   if((i===u.start-1||i===u.start+u.len)&&r!==0)throw Error("boundary");
   if(i>=u.start&&i<u.start+u.len&&r===0)throw Error("window");
   r=M(r+v);v=M(v+(i%q===u.ell-1||i%q===q-1?-1:1));
 }}
 return best;
}
function primes(N){let p=[];for(let q=5;q<=N;q+=2){let d=3;while(d*d<=q&&q%d)d+=2;if(d*d>q)p.push(q);}return p;}

const out=primes(401).map(scan);
const wins=out.filter(w=>Math.max(w[1].len,w[2].len)>w[0].len);
const ties=out.filter(w=>Math.max(w[1].len,w[2].len)===w[0].len);
if(out.length!==77||wins.map(w=>w[0].q).join()!=="373,383,401"||ties.map(w=>w[0].q).join()!=="281,293")
 throw Error("crossing or tie census");
for(const w of [...wins,...ties])console.log(w);
```
