# Sharp 29-step square rival at the first chord of the depth-64 corridor

For the [first live chord](https://github.com/eliottcassidy2000/math/blob/c44d62d6861101b7b82433ade2a8c22fdaba045b/research/collatz-depth64-earliest-chord-five-all-classes-square-rival-exclusion.md) in the depth-64 nondescending no-111 corridor, the forward mark is at shortcut five, prefix 11011. With chord root q, seed n=(32q²−85)/113, landing y=(81q²+85)/113, and q≡±18 mod 113. **No square rival from below can freshly enter this landing through 28 inverse moves. At 29, every one of the 74,130 dyadic corridor classes contains infinitely many examples.** The reverse word in landing-to-source order is EEEEOEOEOEOEOOOOOOOOOOOOOOOEO; E doubles and O=(2z−1)/3. Its first edge differs from the original odd arrival.

This extends the [independent through-24 exclusion](https://github.com/eliottcassidy2000/math/blob/56b6c7e65737d90634f53833b74b573daa3098f0/research/collatz-step-five-double-square-exclusion-through-24.md). It does not assert that each individual seed has both squares, or prove the two-square benchmark at all *later* landings.

## Uniform short inverse exclusion

A shortest square source is odd: from an even square below n, two forward halvings lead to a smaller square, still below n. If y>n, the path cannot have reached y in those two steps. Hence only sources 1 mod 8 need be searched. In the inverse tree write each height as (Aq²+B)/(113·3^h), where A=81·2^L, h is the number of O steps and L the total. The first step is E. For each O, integrality gives an exact square-root test on q modulo a power of 3. Requiring square-source residue 1 mod 8 is safe at depths at least 3; the first two reverse steps alone cannot reach below n (the first E is followed by either E or O, each ending above n).

The least depth-64 seed in the cited census gives q²>90,000,000,000,000. Write w=z+1 in any reverse state. Even inverse maps w to 2w−1, odd inverse maps it to 2w/3. In the positive integer tree any next state has shifted height at least (2/3)w. Thus projecting a prefix forward in the reverse search with only relaxed O moves gives a lower bound for every continuation of at most the remaining budget; if even that bound stays at least n, remove the entire subtree. All comparisons use the affine coefficient and the same q² lower bound.

The exact replay below leaves one height/integrality/mod-8 candidate at each length 27, 28 and 29. The length-27 equation fails a local square test. After elementary local tests the last two equations are:
```
L=28: X²−339Y²=2445279757, X=16384q, Y=2187v.
L=29: X²−226Y²=15185873998, X=32768q, Y=6561v.
```
Here v² is the proposed rival. For L=28, the unit 97970+5321√339 reduces every positive-norm element to the interval [√(N/ε),√(Nε)). The bound |Y|<√(2·97970·N)/(2√339) leaves only (1979516,±107479). Neither unit ray ever has Y≡0 mod 2187; the period is 162 for each. This closes length 28 on every lift.

## Positive lifts at length 29

Let ε=451+30√226. Start from 783352−51459√226 of norm 15185873998. The requirements X≡32768 mod 65536 (q odd) and Y≡0 mod 6561 hold at j≡850 mod 16384 and j≡1889 mod 2187, respectively. In particular j=18449234+35831808t works. The norm equation modulo 113 forces q≡±18 there. For each positive exponent in the progression the rival is positive and below n; this follows directly from source (43486543872q²−615027896919)/(113·3²⁰) for sufficiently large q. All intermediate inverse values are integers since the terminal source is integral: intermediate values belong to both ℤ[1/3] from the landing and ℤ[1/2] from the source.

The progression of q runs through **every odd residue** modulo every power of 2. To see this, write ε^35831808=a+b√226. Squaring from ε shows v₂(b)=15 and a≡1 mod4, hence v₂(a−1)=30 by the norm equation. More generally for a positive difference m in t the changed coefficients have v₂(b_m)=15+v₂(m) and v₂(a_m−1)=30+2v₂(m): odd powers retain the b valuation by binomial expansion, and squaring adds one since the real part remains odd. On this ray X has valuation 15 and Y is odd. Therefore ΔX=(a_m−1)X+226b_mY has valuation 16+v₂(m). Dividing by 32768 proves the exact distance relation v₂(q(t+m)−q(t))=1+v₂(m). This yields all odd residues modulo 2^59 by a bijection on t modulo 2^58. Each corridor class has an odd chord-root class modulo 2^59 by the forward construction, so it receives infinitely many genuine 29-step square rivals.

For a compressed positive witness on the least corridor address n≡27,584,393,904,123 mod 2^64, use exponent **6810796896469580922880850** on the indicated norm seed. The root is then 229225557045691609 mod 2^59. The enormous exponent is why direct scans over n are not a useful existence test here.

## Exact reverse replay

```js
const M=29, p2=Array.from({length:M+2},(_,i)=>2n**BigInt(i)),
 p3=Array.from({length:M+2},(_,i)=>3n**BigInt(i));
const qs0=90000000000000n,mod=(a,m)=>(a%m+m)%m;
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const small=[];
for(let p=5;p<3000;p++)if(p!==113&&p%2&&p%3&&!small.some(q=>p%q===0))
 small.push(p);
// 113 is skipped as a norm test and handled with its own root class.
const residues=small.map(p=>[BigInt(p),new Set(Array.from({length:p},(_,j)=>j*j%p))]);
const tables=[2,3,113].map(p=>{
 let M=p===2?64:p===3?81:p*p,I=Array.from({length:M},(_,j)=>j);
 return [BigInt(M),[...new Set(I.map(j=>j*j%M))].map(BigInt),
   [...new Set(I.filter(j=>p===2?j%2:p===113?[18,95].includes(j%p):true)
                    .map(j=>j*j%M))].map(BigInt)];
});
function sq3(x,k){let j=0;while(j<k&&x%3n===0n){x/=3n;j++;}
  return j===k||j%2===0&&mod(x,3n)===1n;}
function keep(A,B,C){
 let g=gcd(A,gcd(B,C)); A/=g; B/=g; C/=g;
 for(let [m,vs,qs] of tables){
   let seen=new Set(qs.map(q=>mod(A*q,m)));
   if(!vs.some(v=>seen.has(mod(B*v-C,m))))return false;
 }
 for(let [p,s] of residues)if(C!==0n&&C%p===0n){
   let c=C,v=0;while(c%p===0n){c/=p;v++;}
   if(v%2===1&&!s.has(Number(mod(A*B,p))))return false;
 }
 return true;
}
const hit=[];
function go(L,h,A,B,s){
 let P=p3[h],t=M-L;
 let D=p2[t]*A-32n*p3[t]*P,C=p2[t]*(B+113n*P)-28n*p3[t]*P;
 if(D>=0n&&D*qs0+C>=0n)return;
 D=A-32n*P; C=B+85n*P;
 if((D<0n||D*qs0+C<0n)&&mod(B*113n*P,8n)===1n&&keep(A,113n*P,B))
   hit.push([L,h,s]);
 if(L===M)return;
 go(L+1,h,2n*A,2n*B,s+"E");
 let b=2n*B-113n*P,e=h+1;
 if(e<=4?b%p3[e]===0n:b%81n===0n&&sq3(-b/81n*mod(2n*A/81n,3n),e-4))
   go(L+1,e,2n*A,b,s+"O");
}
go(1,0,162n,170n,"E");
if(JSON.stringify(hit.map(x=>x.slice(0,2)))!==JSON.stringify([[28,19],[29,20]]))
 throw Error(JSON.stringify(hit));
```

All quantities in the recursive search are exact integers. In the inert-prime test the skipped prime 113 is already handled separately, while A and B of the normalized conic have no prime factors outside 2,3,113. Allowing additional false positives in the sieve would not affect the proof if they were subsequently excluded.
