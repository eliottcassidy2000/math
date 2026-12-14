# Integral quadratic defect of the actual depth-two Gilbreath octagon

For the **actual three-output algebra** retaining U=|u|, V=|v| and w=||u|−|v||, the integral quadratic defect transverse to translation is

    Z^5 ⊕ (Z/2)^3     with all divided Frobenius reads;
    Z^6 ⊕ (Z/2)^5     before adding the divided reads.

Only the read at 2 changes this degree. There is no order-four class in the actual generated-algebra quotient, whereas the [enlarged four-wall comparator algebra](https://github.com/eliottcassidy2000/math/blob/613c9fe5c276585108d4a186e660e888e6a411f5/research/heraclitus_physical_gilbreath_depth_two_octagon_gluing_20261214.md) gives a different quotient (a free class can map to torsion under further quotient). The full rational calculation is [here](https://github.com/eliottcassidy2000/math/blob/775961335ed29f22fe13fead3469fcda0146e467/research/ramanujan_gilbreath_physical_depth_two_octagon_simultaneous_gluing.md). If the common translation variable t is included in total degree two, the independent t times degree-one defect adds Z³ and the t² diagonal adds nothing.

## Exact finite presentation

Use ordered physical sectors represented by (2,1),(1,2),(−1,2),(−2,1),(−2,−1),(−1,−2),(1,−2),(2,−1). Their consecutive wall labels cyclically are u−v, u, u+v, v, repeated. For a pair `2l` with l=u,v,u−v the repaired ideal is (2l,l²). For the opposite-sign wall the centered virtual multiset is two u's and two v's against four zeros. Its quadratic generators are 2u(u+v), 2v(u+v), and u²+v²; the term u²+v²+4uv from the formal product is interchangeable with −(u²+v²), because their sum is 2(u+v)². These are all homogeneous quadratic seam ideals by the [integral multiset formula](https://github.com/eliottcassidy2000/math/blob/16f44f7a8105bae15ecd1733988075a3006ffb59/research/rule90_integral_virtual_multiset_lambda_overlap_20261214.md).

Quotient out diagonal quadratics by storing the eight signed successive jumps, including the return jump. The jump groups have ranks 2,2,3,2, repeated. Their direct sum L is free of rank 18. The edgewise group modulo diagonals is the kernel of the three-component sum of jumps into the coefficients of u²,uv,v², of rank 15; its complement in L is torsion-free because it is isomorphic to a subgroup of Z³. For the three-output algebra, the jump image comes from products of the five linear marks u,v,U,V,w, plus δ₂(U),δ₂(V),δ₂(w). Higher divided primes cannot change degree two. To justify this with nonhomogeneous inputs, separate constants and positive-degree parts in the divided sum/product identities; the mixed terms are ordinary polynomials of already present homogeneous pieces, and genuine divided terms on homogeneous positive degree multiply degree by the prime.

In a sector (ε,η,σ), w=σ(εu−ηv). After stripping terms which are t times the original linear marks, the three divided reads have coefficient vectors in u²,uv,v²
     
    ((ε−1)/2,0,0), (0,0,(η−1)/2), ((σε−1)/2, εη, (−ση−1)/2).
    
For example ψ₂(w) has its linear-in-t term 2t w; subtracting w² then dividing by 2 gives the last vector. This also proves the splitting by powers of the translation coordinate in degree two.

The Smith reduction of these 18 columns in L has ten nonzero entries: seven 1s and three 2s. With the three divided-read columns omitted, the nine nonzero entries are four 1s and five 2s. The free ranks in the desired kernel quotient are therefore 15−10 and 15−9; the torsion is unchanged by replacing L with that kernel, since its image under sum is free. Thus the replay computes a group invariant of actual charts, not a rank over a finite field. No higher-degree integral classification or wall descent is claimed.

## Exact replay (JavaScript BigInt Smith operations)

```js
function matrix(){
 const S=[[1,1,1],[1,1,-1],[-1,1,-1],[-1,1,1],[-1,-1,1],[-1,-1,-1],[1,-1,-1],[1,-1,1]];
 const forms=S.map(([e,h,s])=>[[1,0],[0,1],[e,0],[0,h],[s*e,-s*h]]), cols=[];
 const mul=([a,b],[c,d])=>[a*c,a*d+b*c,b*d];
 function coords(j,[a,b,c]){
   let r;
   if(j===0||j===4){r=[c,(a-c)/2];if(b!==-2*r[0]-2*r[1])throw Error("z");}
   else if(j===1||j===5){r=[a,b/2];if(c)throw Error("u");}
   else if(j===3||j===7){r=[c,b/2];if(a)throw Error("v");}
   else {const t=(a+c-b)/2;r=[(a-t)/2,(c-t)/2,t];}
   if(r.some(x=>!Number.isInteger(x)))throw Error([j,a,b,c,r]);return r;
 }
 function add(T){cols.push(T.flatMap((v,j)=>coords(j,v.map((x,k)=>T[(j+1)%8][k]-x))));}
 for(let i=0;i<5;i++)for(let j=i;j<5;j++)add(forms.map(f=>mul(f[i],f[j])));
 add(S.map(([e])=>[(e-1)/2,0,0]));
 add(S.map(([e,h])=>[0,0,(h-1)/2]));
 add(S.map(([e,h,s])=>[(s*e-1)/2,e*h,(-s*h-1)/2]));
 return cols;
}
function smith(cols){
 let M=cols[0].map((x,i)=>cols.map(c=>BigInt(c[i]))), n=M.length,m=M[0].length, ds=[];
 const swapR=(i,j)=>[M[i],M[j]]=[M[j],M[i]];
 const swapC=(i,j)=>M.forEach(r=>[r[i],r[j]]=[r[j],r[i]]);
 const rowadd=(i,j,q)=>{for(let c=0;c<m;c++)M[i][c]+=q*M[j][c];};
 const coladd=(i,j,q)=>{for(let r=0;r<n;r++)M[r][i]+=q*M[r][j];};
 for(let k=0;k<Math.min(n,m);k++){
   let pos;
   for(let i=k;i<n&&!pos;i++)for(let j=k;j<m;j++)if(M[i][j]){pos=[i,j];break;}
   if(!pos)break;
   swapR(k,pos[0]);swapC(k,pos[1]);
   while(true){
     let i=M.findIndex((r,i)=>i>k&&r[k]);
     if(i>=0){rowadd(i,k,-(M[i][k]/M[k][k]));if(M[i][k])swapR(k,i);continue;}
     let j=M[k].findIndex((x,j)=>j>k&&x);
     if(j>=0){coladd(j,k,-(M[k][j]/M[k][k]));if(M[k][j])swapC(k,j);continue;}
     let bad=-1;
     for(let r=k+1;r<n&&bad<0;r++)for(let c=k+1;c<m;c++)if(M[r][c]%M[k][k]){bad=r;break;}
     if(bad>=0){rowadd(k,bad,1n);continue;}
     break;
   }
   ds.push(Number(M[k][k]<0n?-M[k][k]:M[k][k]));
 }
 return ds;
}
const want=[[1,1,1,1,1,1,1,2,2,2],[1,1,1,1,2,2,2,2,2]];
const C=matrix();
if(JSON.stringify([smith(C),smith(C.slice(0,15))])!==JSON.stringify(want))throw Error("Smith mismatch");
```
