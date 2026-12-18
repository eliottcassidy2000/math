# One facet accounts for the parity of the 350-row bank count

The [350-row Ehrhart coefficient periods](https://github.com/eliottcassidy2000/math/blob/6cf54fe01feb4d03f39f1d2c344306ce63716c71/research/septenary350-exact-ehrhart-period.md) are 1, 2, 624, and 28,706,496. Here is the exact geometric origin and size of the first oscillation. In the [three-coordinate model](https://github.com/eliottcassidy2000/math/blob/3c4e69d4b7284fae29dfb506de73359bc813812f/research/septenary350-two-carriers-exact-conductor-and-hilbert-basis.md), **the single facet 7h+y=d accounts for all of the quadratic parity correction**. The coefficient of d² is

| d | quadratic coefficient |
|---|---:|
| even | 12169373 / 17912853504 |
| odd | 21926791 / 35825707008 |

The exact difference is **95/1411072**, about 9.91% of the even coefficient. This is a coefficient of the bank count, not a proportion of banks lost at a single finite scale.

## Convert to the unshifted integer lattice first

Write y=h+2a and c=5d−43h+8b, so (h,a,b) are ordinary integer coordinates. In these coordinates the eight facet support constants, measured in their primitive outward normals, are 0,0,5,1,−1/2,0,−3,−2. Only the fifth is nonintegral: 7h+y=d becomes 4h+a=d/2.

For a facet F with primitive support constant s and normalized area A_F, its contribution to the quadratic coefficient is A_F(1/2−{ds}); this is the facet term of [local Euler–Maclaurin](https://nicole.berline.perso.math.cnrs.fr/Berline-Vergne-Local%20Euler%20Maclaurin.pdf). Thus an integral supporting plane always contributes half its area. On the special facet the contribution is half its area at even d and zero at odd d. Its normalized area is **95/705536**. Projecting a facet along coordinate i and dividing by the absolute i-th component of its primitive normal gives the normalized area by the planar shoelace formula.

For an independent check, the full generating function has leading Laurent coefficients
```
z=+1:  (2944525/17912853504)/(1-z)^4
     + (34487437/35825707008)/(1-z)^3
z=-1:  (95/1411072)/(1+z)^3.
```
The last term contributes ±95/2822144 to the quadratic coefficient. This recovers exactly the two facet values. It explains parity as a single moving layer, not as cancellation among the long vertex periods.

## Exact replay

```js
const R=[[48,8,0,0],[62,10,0,0],[48,8,0,16],[13,2,0,3],[7,1,1,0],[64,8,8,0],[16,2,2,2],[106,14,8,0],[52,7,3,7]].map(([d,h,y,c])=>[d,h,(y-h)/2,(c-5*d+43*h)/8].map(BigInt));
const W=[[0,1,0,0],[0,1,2,0],[0,0,-1,0],[5,-43,0,8],[1,-7,-2,0],[-1,8,2,0],[1,-8,-1,1],[0,0,3,1],[-3,26,1,-4],[-2,18,-3,-4]].map(a=>a.map(BigInt));
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,abs=a=>a<0n?-a:a;
function q(a,b=1n){const z=gcd(a,b)*(b<0n?-1n:1n);return [a/z,b/z];}
const plus=([a,b],[c,d])=>q(a*d+b*c,b*d),neg=([a,b])=>[-a,b],sub=(a,b)=>plus(a,neg(b)),mul=([a,b],[c,d])=>q(a*c,b*d),cmp=(a,b)=>Number(sub(a,b)[0]>0n)-Number(sub(a,b)[0]<0n);
const cross=(p,q,r)=>sub(mul(sub(q[0],p[0]),sub(r[1],p[1])),mul(sub(q[1],p[1]),sub(r[0],p[0])));
const A=[];
for(const w of W){
 const ids=R.flatMap((p,i)=>p.reduce((r,v,k)=>r+w[k]*v,0n)===0n?[i]:[]);
 const g=w.slice(1).reduce(gcd,0n),drop=w.findIndex((v,i)=>i>0&&v!==0n),P=ids.map(i=>R[i].slice(1).flatMap((x,j)=>j+1===drop?[]:[q(x,R[i][0])]));
 if(P.length<3)continue;
 P.sort((a,b)=>cmp(a[0],b[0])||cmp(a[1],b[1]));
 const chain=P=>{const L=[];for(const p of P){while(L.length>=2&&cross(L.at(-2),L.at(-1),p)[0]<=0n)L.pop();L.push(p);}return L.slice(0,-1);};
 const L=chain(P).concat(chain(P.slice().reverse()));let V=q(0n);
 for(const [i,p] of L.entries()){const r=L[(i+1)%L.length];V=plus(V,sub(mul(p[0],r[1]),mul(p[1],r[0])));}
 const area=q(abs(V[0])*g,2n*V[1]*abs(w[drop]));if(area[0])A.push([q(w[0],g),area,ids]);
}
const sum=A.reduce((n,[,x])=>plus(n,x),q(0n)), b0=q(sum[0],2n*sum[1]),b1=A.filter(([h])=>h[1]===1n).reduce((s,[,v])=>plus(s,q(v[0],2n*v[1])),q(0n));

if(b0.join("/")!=="12169373/17912853504"||b1.join("/")!=="21926791/35825707008")throw Error("facet coefficients");
{const H=[48,62,13,7,64,16,106,52,48], S=H.reduce((a,b)=>a+b);
const A=Array.from({length:S},(_,d)=>{
 let n=0;for(let h=Math.ceil(d/8);6*h<=d;h++)for(let y=h%2;y<=h;y+=2){
  if(6*h+y>d||7*h+y<d)continue;
  const l=Math.max(0,17*h+4*y-3*d,5*d-31*h-12*y),r=Math.min(8*h+y-d,d-4*h-3*y);
  const c=l+((5*d-43*h-l)%8+8)%8;if(c<=r)n+=1+Math.floor((r-c)/8);
 }return n;
});
for(const h of H)for(let i=S-1;i>=h;i--)A[i]-=A[i-h];

function fac(v){let c=1n;for(let n=2n;n<=BigInt(v);n++)c*=n;return c;}
function bin(i,k){if(i<k)return 0n;let z=1n;for(let j=0;j<k;j++)z*=BigInt(i-j);return z/fac(k);}
const pol=A.map(BigInt);
const P=(e,k)=>pol.reduce((a,v,i)=>a+v*bin(i,k)*((e===1?(k%2):(i%2))?-1n:1n),0n);
// At z=1-w: D/w^9 = product H * (1 - sum(H-1) w/2 + ...).
const D=H.reduce((a,b)=>a*BigInt(b),1n),D2=H.reduce((a,b)=>a+BigInt(b-1),0n);
const a4=q(P(1,5),D),a3=q(2n*P(1,6)+D2*P(1,5),2n*D);
const e=H.filter(h=>h%2===0),o=H.length-e.length;
const b3=q(P(-1,e.length-3),2n**BigInt(o)*e.reduce((a,b)=>a*BigInt(b),1n));
const center=plus(a4,q(a3[0],2n*a3[1])),parity=q(b3[0],2n*b3[1]);
if(plus(center,parity).join('/')!==b0.join('/')||sub(center,parity).join('/')!==b1.join('/'))throw Error('pole check');}
```
