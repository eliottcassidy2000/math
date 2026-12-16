# The sharp affine primorial-padding factor for the cap-14 reflected shelf is three

For Heraclitus's specific optimal cap-14 nested shelf, keep the least phase dilation lambda from the [eight-phase prime-wheel analysis](https://github.com/eliottcassidy2000/math/blob/0617670cb2d0f8b8201b5cb376bd5be9ddc78c52/research/gilbreath-height-fourteen-reflected-primorial-shelf-obstruction.md). If L=t−6 and P is the product of the odd primes <=L, then for every t>=19
```
B_min is one of P, 2P, 3P;    the factor three is attained at t=28.
```
This sharpens the [four-prime union bound of 49](https://github.com/eliottcassidy2000/math/blob/b7e8e190aace7f3f1a26a168fe691c6c334a8262/research/gilbreath-reflected-plateau-exact-padding-via-six-offset-wheel.md). It prices affine repairs of this particular synthetic shelf, not actual consecutive-prime realization.

## Intersect all missing residues, rather than reserving one

The plateau has L vertices and forces P|B. Only odd primes p in (L,L+12] remain. Write delta=p−L. If p|B there is no obstruction for sufficiently large t. Otherwise put w=B/lambda mod p. Shift to the plateau's first vertex and divide all offsets by 2B. The plateau occupies 0,...,L−1, leaving the ordered residues −delta,...,−1 mod p. The 12 remaining vertices have normalized form i+g_i/w. The eight prefix indices are −8,...,−1 and their g_i are negative unpadded partial-sum offsets from the plateau. The four suffix indices, reduced mod p, are −delta,...,3−delta, with positive g_i. For any missing residue r, its possible occupancy therefore requires
```
w in {g_i/(r−i) : i != r},
```
and a full wheel occurs precisely in the **intersection** of these sets over every missing r.

All numerators have absolute value <=85 and all nonzero denominators have absolute value <=11. For p>4000, equalities of these small fractions, including equalities after multiplying one by 2 or 3, are rational equalities: any nonzero cross product has absolute value less than p. This makes the test independent of the size of the prime. Because p is odd only delta opposite in parity to L is relevant. Computing the rational intersections gives:
```
phase  delta   forbidden w, where nonempty
 0       1     -55/7, -55/6, -53/5, -12, -14, -18, -10, -22/3
 1       2     -28
 2       1     -40/7, -13/2, -37/5, -17/2, -28/3, -7, -14, -18, -11
 3       2     -26/3, -21, -12, -9
 4       1     -9, -59/6, -11, -25/2, -14, -18, -10, -22/3
 5       2     -16, -28, -12
 6       1     -46/7, -15/2, -43/5, -9, -28/3, -7, -14, -18, -11
 7       2     -21, -9
```
All other offsets have empty intersection for their parity. Thus **only one possible prime** can veto padding at large t: p=L+1 for even t, or p=L+2 for odd t. In any row of the table no w,2w,3w are all listed. The first two do coexist only with base w=−7 at phase 2, w=−9 at phase 4, or w=−9 or −7 at phase 6. Consequently one of P,2P,3P always works; the table gives the exact choice using w=P/lambda modulo that one possible prime. For the other five phases at most 2P is needed at sufficiently large t.

## Finite range and exact attainment

Here is an independent replay of both the rational intersections and the bounded small-prime check. It reports the table and verifies that through t=4006 every t>=19 admits one of the three multipliers. At depth 28, p=23 and P=3*5*7*11*13*17*19 is 19 mod 23; lambda=3. Thus w=−9 and 2w=−18 both fail there. The code verifies that 3P works also at 29 and 31. This makes the global factor three sharp, without claiming its attainment infinitely often.

```js
const front=[[0,2,5,6,14,14,0,14],[1,1,3,8,14,0,14,14],
 [1,2,3,6,14,0,0,14],[0,1,3,6,0,14,14,14],
 [4,4,5,8,14,14,0,14],[1,5,1,6,14,0,14,14],
 [1,2,7,8,14,0,0,14],[2,3,1,8,0,14,14,14]];
const end=[[10,8,2,2],[10,2,4,2],[10,8,4,6],[10,2,6,0]];
const lambda=[3,21,3,15,3,3,15,15];
function fringe(h,d){
  let v=-front[h].reduce((a,b)=>a+b,0);
  const f=front[h].map((x,i)=>{const p=[i-8,v];v+=x;return p;});
  v=0;
  return f.concat(end[h%4].map((x,i)=>[i-d,v+=x]));
}
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function rat(n,d){
  const g=gcd(n,d)*Math.sign(d);
  return (n/g)+"/"+(d/g);
}
for(let h=0;h<8;h++)for(let d=1;d<=12;d++)if((h+d)%2){
  const f=fringe(h,d);
  let S=null;
  for(let r=-d;r<0;r++){
    const T=new Set(f.filter(([i])=>r!==i).map(([i,v])=>rat(v,r-i)));
    S=S===null?[...T]:S.filter(w=>T.has(w));
  }
  if(d!==(1+h%2)&&S.length)throw Error([h,d,S]);
  const set=new Set(S);
  for(const w of S){
    const [n,b]=w.split("/").map(Number);
    if(set.has(rat(2*n,b))&&set.has(rat(3*n,b)))throw Error([h,w]);
  }
  if(S.length)console.log(h,d,S);
}
const prime=p=>p>=2&&!Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},
 (_,i)=>i+2).some(d=>p%d===0);
let P=1n;
for(let t=9;t<=4006;t++){
  const L=t-6,h=t%8;
  if(L>2&&prime(L))P*=BigInt(L);
  if(t<19)continue;
  function admissible(u){
    for(let p=L+1;p<=L+12;p++)if(prime(p)){
      const b=Number(P*BigInt(u)%BigInt(p));
      if(!b)continue;
      const d=p-L,F=fringe(h,d);
      let all=true;
      for(let r=-d;r<0;r++)
        if(!F.some(([i,v])=>((r-i)*b-lambda[h]*v)%p===0)){
          all=false;break;
        }
      if(all)return false;
    }
    return true;
  }
  const a=[1,2,3].find(admissible);
  if(!a||(t===28&&a!==3))throw Error([t,a]);
}
```

This uses the complete missing-residue fiber, not a union bound on one fringe. The [marked dyadic clock](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc) motivates preserving the phase along the plateau; [robust tournament reads](https://github.com/eliottcassidy2000/math/commit/9654fd82e2cd7ccfd5dd7f7b355672e414e33a9e) distinguish a true certificate from a sufficient single-site test; [guarded Ferrers allocation](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b) suggests separating the long common block and its finitely many marked boundary slots.
