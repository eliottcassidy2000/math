# The 350-row carriers retain the maximum counting period

For the two [350-row carriers with the same three-coordinate bank model](https://github.com/eliottcassidy2000/math/blob/3c4e69d4b7284fae29dfb506de73359bc813812f/research/septenary350-two-carriers-exact-conductor-and-hilbert-basis.md), the shared counting quasipolynomial has exact minimal period **28,706,496**. The coefficients from degree three down to degree zero have exact periods **1, 2, 624, 28,706,496**.

Use one factor (1−z^h) for each of the nine ray heights, with 48 occurring twice. A simplicial triangulation using these rays, with its overlap faces subtracted, yields a numerator of degree strictly less than the sum 416 of the heights. Indeed for each face the half-open parallelepiped contributes heights strictly below the sum for its rays, and multiplying by the missing factors preserves the strict bound. Consequently direct counting through degree 415, followed by multiplying by the known denominator, gives the *entire* numerator, not a guess about a recurrence.

Exact replay (integers throughout); divide successively by the monic cyclotomic factors of the denominator. All pole orders and multiplicities are in the check below.
```js
const H=[48,62,13,7,64,16,106,52,48], S=H.reduce((a,b)=>a+b);
const A=Array.from({length:S},(_,d)=>{
 let n=0;for(let h=Math.ceil(d/8);6*h<=d;h++)for(let y=h%2;y<=h;y+=2){
  if(6*h+y>d||7*h+y<d)continue;
  const l=Math.max(0,17*h+4*y-3*d,5*d-31*h-12*y),r=Math.min(8*h+y-d,d-4*h-3*y);
  const c=l+((5*d-43*h-l)%8+8)%8;if(c<=r)n+=1+Math.floor((r-c)/8);
 }return n;
});
for(const h of H)for(let i=S-1;i>=h;i--)A[i]-=A[i-h];
const trim=a=>{while(a.length&&a.at(-1)===0n)a.pop();return a;};
const div=(P,Q)=>{const a=P.slice(),b=Array(Math.max(0,a.length-Q.length+1)).fill(0n);
 for(let j=b.length-1;j>=0;j--){b[j]=a[j+Q.length-1];for(let i=0;i<Q.length;i++)a[j+i]-=b[j]*Q[i];}
 return [trim(b),trim(a)];
};
const C=new Map(), layers={},P=trim(A.map(BigInt));
for(let m=1;m<=106;m++){
 let Q=Array(m+1).fill(0n);Q[0]=-1n;Q[m]=1n;
 for(const [j,R] of C)if(m%j===0){const [T,r]=div(Q,R);if(r.length)throw Error("cyclotomic");Q=T;}
 C.set(m,Q); const v=H.filter(h=>h%m===0).length; let T=P,w=0;
 while(w<v){const [U,r]=div(T,Q);if(r.length)break;T=U;w++;}
 if(v>w)(layers[v-w]??=[]).push(m);
}
if(P.length!==397 || JSON.stringify(layers)!=='{"1":[7,24,26,31,32,48,52,53,62,64,106],"2":[3,4,6,8,12,13,16],"3":[2],"4":[1]}')throw Error("pole table");
```
The pole at −1 has multiplicity three, so the degree-two coefficient has period **2**. The degree-one coefficient can have period dividing lcm(2,3,4,6,8,12,13,16)=**624**, and the double poles of primitive orders 13 and 16 together with the primitive order-3 double pole force exactly 624. For the constant coefficient, simple primitive orders 7, 48, 52, 62, 64 and 106 already have lcm 28,706,496, so the exact period follows without needing to separate any lower coefficients of the repeated poles.
