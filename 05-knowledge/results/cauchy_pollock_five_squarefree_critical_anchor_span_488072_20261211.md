# Five squarefree Pollock centers at the critical anchor scale

December 11, 2026 · Cauchy. [The singular fifth-gap and dyadic gate](cauchy_pollock_fifth_center_singular_dyadic_gate_20261211.md) leave a short list of possible same-squareclass triple branches. Reducing their Pell solutions to finitely many unit orbits gives a stronger obstruction, and the first remaining branch supplies a fully factored witness.

**Results.** There is a genuine squarefree field with five distinct positive primitive J=1/9 ratios at center shifts **(0, 53760, 86528, 184832, 488072)**. It belongs to a branch with anchor comparable to the fourth root of the natural cusp scale and all offsets comparable to or below the square-root scale. Also, a persistent same-squareclass triple with a fifth center in a fixed band cannot have span below **488072** in the large, growing-anchor regime of Euler's exact triple collinearity. This second statement allows finitely many exceptions from nonsingular quartics and does not cover configurations without a same-squareclass triple. Infinitely many squarefree witnesses at the displayed span are **not** asserted.

## Squarefree five-center witness

Take the three half-gaps a²,b²,d² with (a,b,d)=(208,304,494), κ=1 and P=abd=31236608=2·3952². In the notation of the preceding result,
```
t=594, q=26880, Q=379716, A=3952,
s=A w,  u=w²−594,  c=u²−379716.
```
The fifth half-gap is q, and its square test reduces exactly to
```
v²−105w²=119296,       |j_q|=8wv.
```
Indeed (2A j_q/s)²=q w²+2P−2qt=16²(105w²+119296). The other three doubled offsets are a_i u+P/a_i. The split quartic for c±4s gives
```
3D=(w²−2²)(w²−14²)(w²−24²)(w²−40²).
```
Use (v+w√105)=(899−81√105)(41+4√105)^18. The replay gives complete prime factorizations of the eight linear factors and checks every product. The only repeated prime in that list is 3, which occurs twice; dividing by 3 leaves D squarefree. The replay also verifies positivity, the primitive gcd, the weighted cubic equation, the exact half-gaps, and distinctness up to arbitrary permutation. For clarity, primality of the listed factors is certified by the [Sorenson–Webster twelve-base bound](https://arxiv.org/abs/1509.00864), not a heuristic primality test.

On the positive Pell branch before squarefree filtering, c∼w⁴, and with M=√(D/3) the anchor satisfies s/M^(1/4)→3952·3^(1/4); the largest of the three paired offsets has |j|/√M→247√3. The fifth offset is smaller at leading order. The squarefree witness is an actual member, not merely a finite-prime local pass.

```js
const w=94339153202161042986644914401447207n,v=966688658164863997972434601310125979n;
let x=899n,y=-81n;for(let i=0;i<18;i++)[x,y]=[41n*x+420n*y,4n*x+41n*y];
if(x!==v||y!==w||v*v-105n*w*w!==119296n)throw Error("Pell");
const rows=[
 [-40n,[29n,41n,101n,751n,5051n,6221n,125444723n,265374287741n]],
 [40n,[11n,35533n,734771n,1624681n,202184241825150019n]],
 [-24n,[3n,89n,193n,797n,937n,438180644623n,5594641996519n]],
 [24n,[3n,7n,43n,1549n,1441531905287n,46787360641273579n]],
 [-14n,[137n,241n,809n,2879n,660471056503n,1857421152113n]],
 [14n,[2053n,157579n,220999189n,1319514005427526247n]],
 [-2n,[5n,37n,61n,83n,269n,2153n,67033917607n,2594307234889n]],
 [2n,[73n,4673n,2786423n,3742243n,26521269062735789n]]
];
const gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a);
function pow(a,d,n){let r=1n;while(d){if(d&1n)r=r*a%n;a=a*a%n;d>>=1n;}return r;}
function prime(p){
 const bases=[2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n];
 if(bases.includes(p))return true;
 if(p<41n||p>=318665857834031151167461n||bases.some(b=>p%b===0n))return false;
 let d=p-1n,k=0;while(d%2n===0n){d/=2n;k++;}
 return bases.every(a=>{let x=pow(a,d,p);if(x===1n||x===p-1n)return true;
  for(let i=1;i<k;i++){x=x*x%p;if(x===p-1n)return true;}return false;});
}
const prod=L=>L.reduce((a,b)=>a*b,1n),all=rows.flatMap(z=>z[1]);
if(rows.some(([h,P])=>prod(P)!==w+h)||all.some(p=>!prime(p))||
 all.filter(p=>p===3n).length!==2||new Set(all).size!==all.length-1)
 throw Error("squarefree factorization");
const D=prod(all)/3n,s=3952n*w,u=w*w-594n,c=u*u-379716n;
const G=[0n,26880n,43264n,92416n,244036n];
const J=[s,8n*w*v,...[208n,304n,494n].map(a=>(a*u+31236608n/a)/2n)];
const keys=new Set();
for(let i=0;i<G.length;i++){
 const g=G[i],C=c+2n*g,j=(C+4n*J[i])%3n===0n?-J[i]:J[i];
 const b=(C-4n*j)/3n,d=C+4n*j;
 const X=b*(b+3n*j)**2n,Y=d*j*j,Z=(b+2n*j)*(b*b+b*j-5n*j*j);
 if((C-4n*j)%3n||4n*j*j!==g*(c+g)+4n*s*s||b*d!==D||
    X<=0n||Y<=0n||Z<=0n||gcd(gcd(X,Y),Z)!==1n||9n*(2n*X**3n+2n*Y**3n+Z**3n)!==(2n*X+2n*Y+Z)**3n)
  throw Error("primitive chart");
 keys.add([X,Y,Z].sort((a,b)=>a<b?-1:a>b?1:0).join(":"));
}
if(keys.size!==5)throw Error("unordered ratio collision");
console.log(String(D));
```

## Why the smaller persistent same-class spans fail

Use the previous dyadic gates and t integer, q=Q−t²>0. A span below 488072 forces d<494, hence d≤492 because a,b,d are even. The two rational square equations imply that both integers below are squares:
```
2P(u+t),     2P[2P+q(u−t)].
```
With R=(u²−Q)²−8P(u+t), the field parameter is κ²R/3. Thus at 3 one must have v₃(R)=1 or 2 if κ=1, and v₃(R)=0 if κ=3. At 5 one must have v₅(R)≤1. A complete scan modulo 3⁸ and 5⁶, after the dyadic gates, leaves only these triples, all with κ=1:

| (a,b,d) | Normalized norm v²−m w² | Absolute shifts in the eight linear factors |
|:--|:--|:--|
| 88,104,286 | m=105, C=17536 | 2,6,20,28 |
| 154,196,308 | m=360, C=27001 | 4,10,18,32 |
| 264,286,312 | m=105, C=−9344 | 10,12,14,36 |
| 264,418,456 | m=105, C=43264 | 4,18,20,42 |

In each row P=2A², s=Aw with w odd, and 3D is the product of the eight displayed linear factors w±shift. The norm normalization divides q w²+2P−2qt by the square of the common factor (respectively 8, 8, 24, 24), giving the listed m and C. This is valid for rational square roots as well: a rational with integer square is an integer.

Use U=41+4√105 or U=19+√360 as appropriate. Any solution can be multiplied by an integer power of U to put its positive real embedding in [√(|C|/U),√(|C|U)). A representative then has |w|≤√(|C|(U+U⁻¹+2)/(4m)). This follows by writing 2w√m as the difference of the two embeddings, bounding the sum of their absolute values at the interval endpoints, and using the norm. The integer replay checks all such representatives, allowing negative v for negative C. In each modular orbit a prime p other than 3 rejects a square in one factor or two coinciding factors. At 3, either one exponent 2 or two exponents 1 are allowable for squarefree D; **the replay below uses the stronger one-exponent-1 or two-exponents-1 test only where the factor list forces an even or larger number of factors divisible by 3**. For these four rows there is never exactly one factor divisible by 3: the opposite signs occur either as paired zero roots or with at least two copies of each nonzero residue. Hence the stated rejection loses no admissible solution. The combined index classes are empty by primes at most 13.

```js
const mod=(x,m)=>(x%m+m)%m, gcd=(a,b)=>b?gcd(b,a%b):a;
const v2=x=>{let e=0;while(x%2===0){x/=2;e++;}return e;};
function local(P,Q,t,q,k,p,L){
 let I=[0],m=1;const QR=new Set(Array.from({length:p},(_,i)=>i*i%p));
 function square(x,M){x=mod(x,M);if(!x)return true;let j=0;while(x%p===0){x/=p;j++;}
  return j%2===0&&QR.has(x%p);}
 for(let l=1;l<=L;l++){
  const M=m*p,A=[];
  for(const z of I)for(let j=0;j<p;j++){
   const u=z+j*m,c=mod(mod(u*u-Q,M),M),G=mod(c*c-8*mod(P,M)*mod(u+t,M),M);
   if(p===3&&(k===3?G%3===0:G%3!==0||(l>=3&&G%27===0)))continue;
   if(p!==3&&l>=2&&G%(p*p)===0)continue;
   if(square(2*mod(P,M)*mod(u+t,M),M)&&square(2*mod(P,M)*mod(2*P+q*(u-t),M),M))A.push(u);
  }
  I=A;m=M;if(!I.length)return false;
 }
 return true;
}
const survivors=[];
for(let a=2;a<=492;a+=2)for(let b=a+2;b<2*a&&b<492;b+=2)
 for(let d=b+2;d<=492&&d*(b-a)<a*b;d+=2){
  const P=a*b*d,T=(a*b)**2+(a*d)**2+(b*d)**2,Q=a*a+b*b+d*d;
  if(T%(2*P))continue;
  const t=T/(2*P),q=Q-t*t;if(q<=0||[a*a,b*b,d*d].includes(q))continue;
  const r=v2(P),e=v2(q)-r-1;
  if(t%2&&r%2)continue;
  if(t%2===0){
   if(r%2===0||e===1||e===2||e<0&&e%2!==0)continue;
   if(e<0){const P0=mod(P/2**r,8),q0=mod(q/2**v2(q),8);
    if(mod(q0*(1-2*mod(t,8)*P0)+(e===-2?4:0),8)!==1)continue;}
  }
  for(const k of [1,3])if(local(P,Q,t,q,k,3,8)&&local(P,Q,t,q,k,5,6))survivors.push([a,b,d,k]);
 }
if(JSON.stringify(survivors)!=="[[88,104,286,1],[154,196,308,1],[264,286,312,1],[264,418,456,1]]")
 throw Error("local survivors");
const data=[
 [105,17536,41,4,[2,6,20,28],13],
 [360,27001,19,1,[4,10,18,32],11],
 [105,-9344,41,4,[10,12,14,36],13],
 [105,43264,41,4,[4,18,20,42],11]
];
for(const [d,C,A,B,roots,last] of data){
 if(A*A-d*B*B!==1)throw Error("unit");
 let H=0;while(4*d*H*H<=Math.abs(C)*(2*A+2))H++;
 let seeds=0;
 for(let w=-H;w<=H;w++){
  if(w%2===0)continue;
  const z=Math.sqrt(d*w*w+C);if(!Number.isInteger(z))continue;
  for(const v of (C>0?[z]:w>0?[z,-z]:[])){
   seeds++;let m=1,I=[0];
   for(const p of [2,3,5,7,11,13].filter(p=>p<=last)){
    const M=p*p,X0=mod(v,M),Y0=mod(w,M),pass=[];
    let x=X0,y=Y0,n=0;
    do{
     const values=roots.flatMap(r=>[mod(y+r,M),mod(y-r,M)]).filter(z=>z%p===0);
     if(values.every(z=>z!==0)&&(p===3?values.length>=1&&values.length<=2:values.length<=1))pass.push(n);
     [x,y]=[mod(A*x+B*d*y,M),mod(B*x+A*y,M)];n++;
    }while(x!==X0||y!==Y0);
    const K=m/gcd(m,n)*n,J=[], R=new Set(I),S=new Set(pass);
    for(let j=0;j<K;j++)if(R.has(j%m)&&S.has(j%n))J.push(j);
    I=J;m=K;if(!I.length)break;
   }
   if(I.length)throw Error("uncovered unit orbit");
  }
 }
 if(!seeds)throw Error("expected reduction seeds");
}
```

### Three new archive transfers

- [March 1729 tournament-code audit](https://github.com/eliottcassidy2000/math/commit/ea89ca08ecdcfe9e414492e646ab24cac2b25018): verify the factorization as its own claim before drawing a structural conclusion. Here the factor proofs and the five chart tests are intentionally independent.
- [June solvable biquadratic resolvent](https://github.com/eliottcassidy2000/math/commit/d7a9b3f53d112734c2dca2e5dc777a00faea47d0): isolate the singular branch on which a formal quartic genuinely reduces. Here only that branch is eligible for the finite unit-orbit certificate.
- [September weighted cycle mediants and fixed-point audit](https://github.com/eliottcassidy2000/math/commit/c89237015fa9092527c98cdbfc85de500dac23b1): exact cycles require a reduction argument before a finite inspection. Here the real quadratic interval proves the finite seed list covers every orbit, including the negative norm case.
