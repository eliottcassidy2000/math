# Degree-five polynomial phase census: 135 phases, eleven enduring decimal labels

2026-12-22, Cauchy. Independent replay; the concurrent [Hardy census](https://github.com/eliottcassidy2000/math/commit/6c7a30c54350d6818ccec28dccba3f907baedd4e) agrees and uses a sharper cubic-period bound. Our elementary quadratic-on-progressions reduction supplies a separate all-degree certificate. Extension of the degree-four 17-phase theorem in [a0c7077](https://github.com/eliottcassidy2000/math/commit/a0c70770ea1d756153a6c684598964889ce595e0), in the all-order decimal clock discussion. A phase means P(0)=0, P(j)=sum_{i=1}^5 c_i binom(j,i) mod 1 with ||P(j)|| <= 3/25 for all integer j>=0. All conclusions concern this model, not the decimal expansion of pi.

**Theorem.** Exactly 135 degree-at-most-five phases exist. They are sums of compatible primary tapes on periods 2, 3, 5, 11; component counts, including zero, are 7,17,17,3. The full denominator divides 237600. Exactly 13 phases have their decimal image 10P in the phase set; exactly 11 survive two successive decimal multiplications, and those eleven survive indefinitely. They are the nine period-three tapes (0,a,b)/9, a,b in {-1,0,1}, and the two Legendre tapes ±j^5/11. For every D>=1, no nonzero phase with all intermediate decimal labels admissible satisfies 10^D c=Jc, Jc_i=c_i+c_{i+1}. Hence this exact finite bank rejects every nonzero coherent sixth-order phase.

## Reduction to a small periodic register

By Weyl's polynomial equidistribution theorem, an irrational nonconstant coefficient would give an equidistributed polynomial; thus all coefficients are rational. Decompose the polynomial in ordinary powers into prime-primary parts. To isolate p^a in the common monomial denominator Q, take j multiples of Q/p^a. This eliminates all other components and permutes the p^a residues, because P(0)=0. Consequently every primary tape separately lies in the arc.

Let m_p=floor(log_p d)+v_p((d-1)!) for d=5. For primitive integral numerator F mod p^a, some derivative coefficient has valuation <= floor(log_p d); evaluating at 0,...,d-1 and using rational Lagrange interpolation shows some derivative value has valuation <=m_p. Otherwise every derivative coefficient, after multiplying by (d-1)!, would be divisible by p^(m_p+1), a contradiction. If a>=2m_p+2, moving from that point in steps p^(a-s-1), where s is its derivative valuation, yields a nonconstant affine p-grid mod 1 (all Taylor terms of degree >=2 vanish). The arc cannot contain that grid. Therefore a<=2m_p+1, giving a<=11,5,3 for p=2,3,5 respectively. For p>d, a<=1. In that case the [classical Weil additive character bound, stated in Wan et al.](https://www.math.uci.edu/~dwan/IndexChar.pdf), together with real part >=cos(6pi/25)>1/sqrt(2), gives p<2(d-1)^2=32.

**Period compression lemma.** Instead of enumerating phases over these prime-power denominators, put H=p^ceil(a/3). On every progression j+tH the polynomial modulo 1 has degree <=2 in t (higher monomial terms vanish mod p^a). Its real lifts in [-3/25,3/25] have second differences in [-12/25,12/25]. Their second differences modulo 1 coincide, so the lifts have one constant second difference; boundedness on t>=0 forces the whole progression constant. Thus H is a period of the phase. This yields the much shorter candidate periods 16,9,5,7,11,13,17,19,23,29,31. The argument works for any degree, not just five, and retains the actual named progression.

For any period T and d, the exact finite polynomial bank is obtained by solving the triangular conditions
 T c_k + sum_{i=k+1}^d binom(T,i-k+1)c_i=0 mod 1, k=d,...,1.
These are precisely P(j+T)=P(j), by binomial translation and uniqueness of Newton coefficients mod 1. Each step has exactly T choices; all coefficients lie in (1/T^d)Z/Z. Thus periodicity, rather than the large denominator, gives an exact finite enumeration.

## Exact local and global counts

|T|16|9|5|7|11|13|17|19|23|29|31|
|--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
|valid|7|17|17|1|3|1|1|1|1|1|1|

The dyadic phases are s*1[j odd]/32 for -3<=s<=3. The ternary phases are nine tapes (0,a,b)/9, a,b in {-1,0,1}, and eight tapes (0,a,b)/27, (a,b)=(-2,-1),(1,2),(1,-1),(-2,2),(2,1),(2,-2),(-1,1),(-1,-2). The quintic phases are zero and sixteen period-five tapes with values in {-3,-2,-1,0,1,2,3}/25 (the recurrence replay below lists them). The eleven-prime phases are zero and ±j^5/11. In particular all exact local phase periods are 2,3,5,11, respectively.

The CRT makes the primary tape entries independent. All sums of four signed representatives lie in [-12/25,12/25] before reduction. A mixed tape therefore meets the arc iff its sum of minima and sum of maxima individually lie in the allowed arc. The numbers by nonzero prime support are:
 none:1; {2}:6; {3}:16; {2,3}:46; {5}:16; {2,5}:24; {3,5}:24; {11}:2. No other support occurs. Total 135.

For the decimal label seam: ×10 removes all 5-components (unless zero) and all 3-components of denominator 27. The 11-components do not occur in mixed phases. The only dyadic nonzero labels that survive one step are ±3/32 alone (their images are ∓1/16); a second step removes both. The stable set is exactly the nine ternary labels and two Legendre labels. On it ×10 acts as identity on the former and sign reversal on the latter. J translates P(j) to P(j+1)-P(1). The finite checks below verify the seam at D=1 and at D=2,3 (thereafter the stable set repeats with period two); only zero passes. This supplements the all-order compactness argument, without giving a practical bound on its finite horizon or a pi-specific approximant supply.

## Exact replay (JavaScript, integer arithmetic)

```js
const d=5, Ts=[16,9,5,7,11,13,17,19,23,29,31], out=[];
function choose(n,k){if(k>n)return 0;let b=1;for(let i=1;i<=k;i++)b=b*(n-i+1)/i;return b}
for(const T of Ts){
 const M=T**d,unit=M/T,c=new Int32Array(d+1);
 let valid=[],count=0;let C=Array.from({length:d+1},(_,i)=>choose(T,i));
 function rec(k){
  if(k===0){
   count++;let v=Array.from(c),vals=[];
   for(let j=0;j<T;j++){
    let x=v[0];if(Math.min(x,M-x)*25>3*M)return;
    vals.push(x);for(let i=0;i<d;i++)v[i]=(v[i]+v[i+1])%M;
   }
   valid.push({c:Array.from(c.slice(1)),im:[...new Set(vals)],vals});return;
  }
  let s=0;for(let i=k+1;i<=d;i++)s=(s+C[i-k+1]*c[i])%M;
  let r=(M-s)%M;if(r%T)return;
  for(let b=0;b<T;b++){
   let x=r/T+b*unit;if(k===1&&Math.min(x,M-x)*25>3*M)continue;
   c[k]=x;rec(k-1)
  }
 }rec(d);out.push({T,M,count,valid});
}
console.log(out.map(r=>[r.T,r.count,r.valid.length]));
const parts=out.filter(r=>r.valid.length>1);
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
let M=1;for(let r of parts)for(let v of r.valid)for(let x of v.c)M=lcm(M,r.M/gcd(r.M,x));
let S=[],hist={};
function combine(i,c,L,H,mask){
 if(i===parts.length){S.push(c);hist[mask]=(hist[mask]||0)+1;return;}
 let r=parts[i];for(let v of r.valid){
  let vals=v.im.map(x=>x>r.M/2?x-r.M:x).map(x=>x*M/r.M);
  let l=L+Math.min(...vals),h=H+Math.max(...vals);
  if(-25*l>3*M||25*h>3*M)continue;
  let cp=c.map((x,k)=>(x+v.c[k]*M/r.M)%M);
  combine(i+1,cp,l,h,mask+(v.c.some(x=>x)?1<<i:0));
 }
}
combine(0,[0,0,0,0,0],0,0,0);
const key=x=>x.join(","),mod=x=>(x%M+M)%M,T=x=>x.map(v=>mod(10*v)),J=x=>x.map((v,k)=>mod(v+(x[k+1]||0)));
const K=new Set(S.map(key));
const s1=S.filter(v=>K.has(key(T(v)))),s2=s1.filter(v=>K.has(key(T(T(v)))));
console.log(M,hist,S.length,s1.length,s2.length);
console.assert(S.length===135&&s1.length===13&&s2.length===11);
console.assert(s2.every(v=>key(T(T(v)))===key(v)));
for(let D=1;D<=3;D++){
 const locks=S.filter(v=>{let x=v;for(let i=0;i<D;i++){x=T(x);if(!K.has(key(x)))return false;}return key(x)===key(J(v))});
 console.assert(locks.length===1&&locks[0].every(x=>x===0));
}
```

Replay checked 14,280,618 surviving first-coordinate candidate assignments; the count is not a theorem parameter.

## Archive crosswalks
- [March quartic tournament observable at integer points](https://github.com/eliottcassidy2000/math/commit/c0269daf071d4a2435c001e847bbb52471976086): retain a polynomial's complete marked values, rather than just a selected root.
- [Collatz local carry and simultaneous prime-power gates](https://github.com/eliottcassidy2000/math/commit/4a7883035673b83149b68c3e833be043996d98b4): the actual valuation vector determines which finite clock survives.
- [Artin Smith histograms compressed to carry states and a subfield residue register](https://github.com/eliottcassidy2000/math/commit/8c76cbfe383f227bec13b659176dea090e1c1092): compress the underlying residue state before enumerating, rather than scanning all prime-power addresses.
