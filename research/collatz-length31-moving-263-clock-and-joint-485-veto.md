# A moving eleven-phase third-square veto and the sharp joint modulus 485

This answers the question about the eight marked step-five length-31 rays at norm offset 22086881909. The sum n+z is indeed **constant on each ray modulo 97**, with four values 7,28,68,20 (one per conjugate pair), as [Hadamard’s sharp small-cutoff census](https://github.com/eliottcassidy2000/math/blob/33455d9c53ec328112ce1f9786987ba6f3d89478/research/collatz-marked-pell-sharp-square-cutoffs-71-and-89.md) independently found. In contrast, **263 is the least modulus giving a nonconstant veto on all eight**. It has just two eleven-phase cycles up to rotation and reversal, every output a nonsquare. For both norm offsets together (ten rays), **485=5·97 is the least single modulus excluding the third square on every ray**. This does not assert that 485 is the least possible maximum of a bank of several separate moduli.

## The clock at every precision

Use the [original marked Pell coordinates and stride](https://github.com/eliottcassidy2000/math/blob/b7527a2afbaa951a453cc53adc197dae908b094c/research/collatz-step-five-third-square-excluded-through-32.md): X=65536q, Y=6561w, z=w² and n=(32q²−85)/113. Write D=678 and g=(677+26√D)^214990848. At p=263:
```
g = 108 + 148√D   (mod p)
g^11 = 1 + 17p√D  (mod p²)
n+z = 158X² + 157Y² − 85/113 (mod p).
```
The trace of g² is 103 mod p. Using the common norm X²−DY²=41 mod p, the centered observable has offset 23; thus the uncentered observable obeys T_(h+2)=103 T_(h+1)−T_h+44 mod p. Starting pairs (262,114) and (219,47) give its two cycles. The exact read is never stationary modulo p even though the square-status bit never changes.

Both X and Y are nonzero throughout the eleven phases of each ray. In an eleven-step lift, the derivative of the observable modulo p is 34XY(158D+157), nonzero at every base phase. Binomial expansion of g^11 gives g^(11p^(k−1))=1+17p^k√D mod p^(k+1). Thus at each precision the 11 base classes each lift bijectively through all higher digits of the reported sum. The exact period modulo p^k is 11p^(k−1). The nonsquare obstruction survives at all precisions, and the two disjoint base value sets suffice to distinguish the two families even at precision one.

The finite minimum-modulus search observes the marked state modulo 65536·6561·m (and includes an extra factor 113 when m is divisible by 113). Thus all coordinate divisions and the final division are exact, including moduli that cannot be handled with a multiplicative inverse of 113. The replay returns after a whole cyclic orbit or on the first square phase. It includes all composite moduli below 485, not just prime powers. These are exact local obstructions on named rays, not a bound on other inverse arms or a descent proof.

```js


const D=678n, e=[677n,26n], t=214990848n,U=65536n,V=6561n;
const mod=(x,p)=>(x%p+p)%p;
function mul([x,y],[a,b],m){return [mod(x*a+D*y*b,m),mod(x*b+y*a,m)]}
function pow(x,k,m){let a=[1n,0n];for(;k;k>>=1n){if(k&1n)a=mul(a,x,m);x=mul(x,x,m)}return a}
function eg(a,b){if(!b)return [a,1n,0n];let [g,x,y]=eg(b,a%b);return [g,y,x-(a/b)*y]}
const cases=[[[298844,8159],85943717,71,7,152832669],[[298844,-8159],129047131,71,7,123127940],[[362884,11361],15498813,31,28,108],[[362884,-11361],199492035,31,28,116],[[640864,23251],91478888,7,68,0],[[640864,-23251],123511960,7,68,1],[[3150820,120737],22069429,7,20,1],[[3150820,-120737],192921419,7,20,0],[[214628,161],185840597,5,2,1],[[214628,-161],29150251,5,2,0]];

function vals(r,h,m,stop){
 const p=BigInt(m),M=U*V*(m%113===0?113n:1n)*p,F=pow(e,t,M),s=mul(r.map(BigInt),pow(e,BigInt(h),M),M),sq=new Set(Array.from({length:m},(_,i)=>BigInt(i*i%m))),iv=m%113?mod(eg(113n,p)[1],p):0n;
 let W=s, answer=[];do{
  const q=W[0]/U,w=W[1]/V,x=32n*q*q-85n,v=mod((m%113?x*iv:x/113n)+w*w,p);
  if(stop&&sq.has(v))return null;answer.push(Number(v));W=mul(W,F,M);
 }while(W.join()!==s.join());return answer;}

const all=[],common=[];for(let m=2;m<=485;m++){
 const A=cases.map(([r,h])=>vals(r,h,m,true));
 if(A.every(Boolean))all.push(m);if(A.slice(0,8).every(Boolean))common.push(m);
}
if(all.join()!=="485"||common.join()!=="97,194,263,291,388,485")throw Error("minima");
const p=263n,g=pow(e,t,p),J=pow(e,11n*t,p*p);
if(g.join()!=="108,148"||J.join()!=="1,4471")throw Error("stride");
const ferr=[262,114,215,246,182,134,251,252,238,110,90], pent=[219,47,195,94,63,127,175,58,57,71,199];
for(let i=0;i<8;i++){
 const [r,h]=cases[i],W=mul(r.map(BigInt),pow(e,BigInt(h),p),p);
 const read=([x,y])=>Number(mod(158n*x*x+157n*y*y-85n*eg(113n,p)[1],p));
 let a=W, R=[];for(let j=0;j<11;j++){if(!a[0]||!a[1])throw Error("derivative"); R.push(read(a));a=mul(a,g,p);}
 const S=i<4?ferr:pent;
 if(a.join()!==W.join()||new Set(R).size!==11||R.some((v,j)=>!S.includes(v)||R[(j+2)%11]!==((103*R[(j+1)%11]-v+44)%263+263)%263))throw Error("orbit");
 const modulo97=vals(r,h,97,false);if(new Set(modulo97).size!==1)throw Error("97 frozen");
}
return [all,common];
```
