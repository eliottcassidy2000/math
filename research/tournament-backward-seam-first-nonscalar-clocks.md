# First nonscalar clock after the backward seam

The [mod-27 result](https://github.com/eliottcassidy2000/math/blob/dccda451cdb7dec4645a12d816fa2d3a212d17ab/research/tournament-backward-seam-mod27-clock-and-nine-vertex-jet-collision.md) multiplies the late Hamilton-path count by a single scalar. At the next relevant precisions the clock genuinely needs two successive counts.

| Seed parity | Modulus | Exact uniform recurrence | First index r | Smallest uniform eventual period |
|---|---:|---|---:|---:|
| even | 81 | H_(r+2)=H_(r+1)+29 H_r | 5 | 54 |
| odd | 729 | H_(r+2)=H_(r+1)+20 H_r | 11 | 162 |

The indices are sharp even allowing *any* constant-coefficient recurrence of order two. No eventual one-scalar law holds at these precisions, already on the transitive two-vertex and one-vertex seeds respectively. On the odd side, scalar multiplication does persist at moduli 81 and 243, by multiplication by the inverse of 2, starting at r=7 and r=9 respectively. The factor 3 in the odd counts means the scalar representative may be reduced modulo one less power of three.

## A finite certificate covering every seed

For q=3^s, the seam operator is `Df(k)=k²f(k)+k(f(k+1)−f(k−1))` on q cyclic addresses. Transitive seeds give monomials. The even seed space is spanned by positive even monomials, and the odd seed space by odd monomials. It suffices to use exponents at most φ(q)+s: on unit addresses the exponent cycles modulo φ(q); at nonunits the powers with exponents ≥s vanish. In each parity a shift by the even period φ(q) leaves the evaluation vector unchanged for exponents at least s. Check the claimed recurrence once on the basis. Substitution of Df for f then gives it at every later r. Once a pair of consecutive counts is known, iterate the two-dimensional recurrence to certify period for that basis and hence for their span.

For sharpness, at r=4,…,8 on the transitive two-vertex seed the residues mod 81 are (49,44,34,14,28). At r=10,…,14 on the transitive singleton the residues mod 729 are (147,438,705,717,237). Neither five-term block obeys any order-two rule modulo its stated modulus (exact check below). On the recurring parts, the consecutive triples (44,34,14) mod 81 and (438,705,717) mod 729 obstruct scalar multiplication: the former gives ac−b²≡27 mod 81, and in the latter divide each count by three and compute ac−b²≡81 mod 243. The same triples recur forever because the periods above hold. The respective seed periods are exactly 54 and 162, not just divisors of those bounds.

The [mod-9 derivative observer](https://github.com/eliottcassidy2000/math/blob/06e7a099f0ee2d596d083e55e6ec90c040bb8e84/research/tournament-backward-seam-mod-nine-and-five.md) anticipates that a low-precision scalar need not identify the family. The [cyclotomic action atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/aca9a0187581fe3ab263199711a538b3ff6455e2/concepts/guarded-computation/cyclotomic-action-versus-layer-degree.md) keeps the action and dimension separate. The [exact cut lower bound](https://github.com/eliottcassidy2000/math/blob/a9cffcb15f71e83913e52ad2b9e06db0eabb34e5/research/petersen-seven-adaptive-distinct-cuts-hamming-obstruction.md) is a different use of a small state summary that is enough at one resolution but not another. These are comparisons, not a Chan–Pak obstruction for general tournaments or an absolute-shtuka construction.

## Exact replay

```js

function check(q,parity,r,b,P){
 let s=Math.round(Math.log(q)/Math.log(3)), phi=q/3*2, v=new Uint32Array(q);v.fill(1);
 const step=h=>h.map((x,k)=>((k*k*x+k*(h[(k+1)%q]-h[(k+q-1)%q]))%q+q)%q);
 const A=[];
 for(let d=1;d<=phi+s;d++){
   for(let k=0;k<q;k++)v[k]=v[k]*k%q;
   if(d%2!==parity)continue;
   let h=v;
   for(let j=0;j<r;j++)h=step(h);
   const x=h[1],y=step(h)[1],z=step(step(h))[1];
   if((z-y-b*x)%q)throw Error([q,d,"recurrence"]);
   let u=x,w=y;
   for(let j=0;j<P;j++)[u,w]=[w,(w+b*u)%q];
   if(u!==x||w!==y)throw Error([q,d,"period"]);
   if(d===(parity?1:2)){
      const H=[x,y];for(let j=2;j<P;j++)H.push((H[j-1]+b*H[j-2])%q);
      if(H.some((_,i)=>i>0&&H.every((x,j)=>x===H[(j+i)%P])))throw Error([q,d,"short period"]);
   }
   A.push(d);
 }
 return A.length;
}


function infer(s,parity,lim){
 let q=3**s,phi=q/3*2, arr=[],v=new Uint32Array(q);v.fill(1);
 for(let e=1;e<=phi+s;e++){for(let k=0;k<q;k++)v[k]=v[k]*k%q;if(e%2===parity)arr.push(v.slice());}
 let first=-1;
 for(let r=0;r<=lim;r++){
  const next=arr.map(R=>R.map((x,k)=>((k*k*x+k*(R[(k+1)%q]-R[(k+q-1)%q]))%q+q)%q));
  let m=1,lambda=0,pass=true;
  for(let j=0;j<arr.length;j++){
   let a=arr[j][1],b=next[j][1],d=1;
   if(!a){if(b){pass=false;break;}continue;}
   while(a%3===0){a/=3;d*=3;}
   if(b%d){pass=false;break;}
   let M=q/d;b/=d;
   if(a*lambda%Math.min(M,m)!==b%Math.min(M,m)){pass=false;break;}
   if(M>m){let l=lambda;while(a*l%M!==b)l+=m;lambda=l;m=M;}
  }
  if(pass)return [r,lambda,m,arr.length];
  arr=next;
 }
 return null;
}
if(check(81,0,5,29,54)!==29||check(729,1,11,20,162)!==246)throw Error("basis");
for(const [s,r] of [[4,7],[5,9]]){
 const z=infer(s,1,r);
 if(!z||z[0]!==r||(2*z[1]-1)%z[2]||z[2]!==3**(s-1))throw Error("odd scalar");
}
for(const [q,H] of [[81,[49,44,34,14,28]],[729,[147,438,705,717,237]]]){
 for(let a=0;a<q;a++)for(let b=0;b<q;b++){
   if(H.slice(0,-2).every((x,i)=>(H[i+2]-a*H[i+1]-b*x)%q===0))throw Error("earlier order-two law");
 }
}
```
