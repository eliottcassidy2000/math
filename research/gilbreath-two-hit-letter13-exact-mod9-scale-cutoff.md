# Exact mod-nine inventory and asymptotic for the two-hit Pascal scale

In the [free-third-letter two-hit calculation](https://github.com/eliottcassidy2000/math/blob/caedb3e946c4e72513b7310c514a9a7599d7b0bd/research/gilbreath-two-local-first-hits-sharp-through-width-2048.md), take the near-barrier family with width b=2k, letters 1,5,13, and alternating/full/alternating masks. Fix the middle gap F=P, where P is the product of primes through b+1. The small-wheel divisor D charges precisely the prime factors p of P for which the normalized block at (C,K)=(-5,1) fills the wheel (including 2, excluding 3). **For dyadic b≥64 this has an exact six-class cutoff**, and as b grows
```
                         log D = (4/5+o(1)) b,
                       log(P/D) = (1/5+o(1)) b.
```
Thus the normalized 8D/P spacing between possible relative excesses above 2P is exponentially small with exponent −b/5. This prices the available scale grid, not the first point surviving the larger wheels. It does not prove an asymptotic for the least admissible excess or a consecutive-prime realization.

## Closed cutoff for all small wheels

For 3<p≤b+1, entry in D is given by this table (all inequalities are in integers):

| p mod 9 | Criterion for inclusion |
|---:|:---|
| 1 | 5p ≤ 9k+5 |
| 2 | 2p < 3k+1 |
| 4 | 2p < 3k+17 |
| 5 | 2p < 3k+7 |
| 7 | 2p < 3k+14 |
| 8 | 5p ≤ 9k+4 |

## Residue interval proof

If p≤k+1 and p≠3, the third period ends already fill the wheel (their step is 3). Otherwise translate the stationary middle block to address 0 and divide by 3 mod p. The exact remaining set is the union of
```
{3j: 0≤j≤k}, {3j−4/3: 1≤j≤k},
{j: 0≤j≤k},  {j+8/3: 0≤j<k}.
```
Write p=3a+1 or 3a+2. The last two sets leave an interval [L,U] in [0,p−1], possibly empty. The first two sets act on it as follows.

* For p=3a+1, the remaining interval is [k+a+3,p−1]. The first set covers residues 0 mod 3 everywhere there, and residues 2 up to 3k−p. For the second set, add s=2a+2 to an address z. Here z+s>p, and the only candidates to be a multiple of 3 between 3 and 3k are z+s−p and z+s. This covers residue a−1 everywhere and residue a−2 up to 3k−s. If a≡0 (p≡1 mod 9) the last residue-1 address is p−3, giving 5p≤9k+5. If a≡1 the residue-1 class is missing altogether, so L must exceed p−3; in that short regime the at most one residue-2 address is covered, because k≥32. This gives 2p<3k+17. If a≡2 the last residue-2 address is p−2 and it must either lie before L or satisfy p−2≤3k−p. The latter inequality already implies the former, giving 2p<3k+14.
* For p=3a+2 the remaining interval is [k+1,2a+3]. The first set covers residue 0 everywhere and residue 1 up to 3k−p. Add s=a+2 for the second. The direct candidate z+s covers residue 1−a throughout; z+s−p provides only the single additional endpoint U=2a+3, and z+s+p>3k whenever the interval is nonempty. If a≡0, residue 2 is missing and its last address U−1 must precede L, so 2p<3k+1. If a≡1, residue 2 has just the exception at U, so U−3 must precede L. Residue 1 is then covered by the first set (k≥32), giving 2p<3k+7. If a≡2 the exception is in residue 1, so the last required address from the first set is U−3; this gives 5p≤9k+4.

An empty interval passes automatically and is within the corresponding table cutoff. The relevant reduced residue classes mod 9 have asymptotically equal logarithmic prime weight by the [prime number theorem in arithmetic progressions](https://academic.oup.com/qjmath/article/75/4/1505/7920892). Four cutoffs are 3b/4+O(1) and two are 9b/10+O(1). Their weights sum to (4/6)(3b/4)+(2/6)(9b/10)=(4/5)b, proving the claim.

## Replay
```js
function primes(n) {
 return Array.from({length:n-1},(_,i)=>i+2).filter(p=>{
  for(let q=2;q*q<=p;q++)if(p%q===0)return false;
  return true;
 });
}
const mod=(x,p)=>(x%p+p)%p;
function fills(b,p,c,t) {
 const A=mod(2*c+t,p), F=mod(c+5*t,p), B=mod(2*c+13*t,p);
 const k=b/2,u=mod(k*A,p),v=mod(u+b*F,p), S=new Set();
 for(let i=0;i<=k;i++){
  S.add(mod(i*A,p)); S.add(mod(v+i*B,p));
  if(i<k){S.add(mod(i*A+c+t,p)); S.add(mod(v+i*B+c+13*t,p));}
 }
 for(let i=0;i<=b;i++)S.add(mod(u+i*F,p));
 return S.size===p;
}


function fast(b,p){
 if(p<=3)return p===2;
 const k=b/2; if(p<=k+1)return true;
 const v=p%3===1?(p+8)/3:(2*p+8)/3,s=p%3===1?(2*p+4)/3:(p+4)/3;
 const [L,H]=p%3===1?[k+v,p-1]:[k+1,v-1];
 if(L>H)return true;
 for(let r=0;r<3;r++){
   let l=L+mod(r-L,3),h=H-mod(H-r,3);
   if(l>h)continue;
   let I=[];
   for(const w of [0,s])for(let j=-2;j<=2;j++){
    const z=w+j*p;if(mod(r+z,3))continue;
    I.push([3-z,3*k-z]);
   }
   I.sort((a,b)=>a[0]-b[0]);
   for(let [a,b] of I)if(a<=l&&l<=b)l=b-mod(b-r,3)+3;
   if(l<=h)return false;
 }
 return true;
}

function cutoff(b,p){
 if(p<=3)return p===2;
 if(p<=b/2+1)return true;
 const k=b/2;return ({
  1:5*p<=9*k+5,
  2:2*p<3*k+1,
  4:2*p<3*k+17,
  5:2*p<3*k+7,
  7:2*p<3*k+14,
  8:5*p<=9*k+4,
 })[p%9];
}
for(let b=64;b<=8192;b*=2)for(let p of primes(b+1)){
 if(cutoff(b,p)!==fast(b,p)||cutoff(b,p)!==fills(b,p,-5,1))
  throw Error("comparison at "+[b,p]);
}
```
