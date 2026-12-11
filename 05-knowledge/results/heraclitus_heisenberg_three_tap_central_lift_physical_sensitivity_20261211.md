# Same Jordan form, different optimal physical readouts

[Fermat's polynomial clock](https://github.com/eliottcassidy2000/math/commit/c027d7fa3eca463cf8a57c0c13ff6064f2a3d5d8) has a central-lift invariant Jordan form, and [Nemenyi's certificate](https://github.com/eliottcassidy2000/math/commit/a40bb4dcb331e78e98f43e3c894bcc98d53ea16f) obtains the optimal six ticks with 22 actual sites for the stated example. The stronger physical invariance fails: one fixed site bank can have full rank for the original and rank 124 for an isojordan lift. Nevertheless **all 25 lifts in the two-parameter family below attain 22 sites and six ticks**, using just two banks between them.

Take right multiplication over F₅ on the Heisenberg coordinates (a,b,c) with product adding ab′ to the central coordinate. Write x=(1,0,0), y=(0,1,0), z=(0,0,1). The family is
```
A_(g,h)=x+y−y²+g(z−1)+h y(z−1),  g,h∈F₅.
```
All have the same reduction at z=1 and therefore the same Jordan form by the cited theorem (which is stated after subtracting the common scalar). Its observer lower bound is 22; at that count five ticks provide only 110 of the required 125 linear equations.

For index 25a+5b+c, the two banks are
```
U = 1,7,18,26,27,37,39,48,50,63,64,67,76,78,83,86,94,102,112,117,118,120
V = 7,9,11,16,25,33,34,37,51,58,61,71,73,76,86,94,99,104,116,117,119,124
```
In all 25 cases the cumulative rank on U at horizons 1 through 5 is 22,44,66,88,110. At horizon six it is 125 except for (g,h)=(0,3),(1,1),(1,3),(1,4),(2,2), where it is 124. Bank V has rank 125 at horizon six in each of those five cases. Thus even a fixed full rank history up to five ticks and a fixed Jordan form do not determine whether the same physical bank finishes on tick six.

## Exact coordinate replay

~~~js
const n=125, mod=x=>(x+100)%5, inv=[0,1,3,2,4];
const idx=(a,b,c)=>mod(a)*25+mod(b)*5+mod(c);
const U=[1,7,18,26,27,37,39,48,50,63,64,67,76,78,83,86,94,102,112,117,118,120];
const V=[7,9,11,16,25,33,34,37,51,58,61,71,73,76,86,94,99,104,116,117,119,124];
const steps=Array.from({length:n},(_,i)=>{
 const a=i/25|0,b=(i/5|0)%5,c=i%5;
 return [idx(a+1,b,c),idx(a,b+1,c+a),idx(a,b+2,c+2*a),
         idx(a,b,c+1),idx(a,b+1,c+a+1)];
});
function replay(g,h,S){
 let rows=S.map(i=>{const v=new Uint8Array(n);v[i]=1;return v});
 const piv=[],out=[];let rank=0;
 for(let t=0;t<6;t++){
  for(const v0 of rows){const v=v0.slice();
   for(let j=0;j<n;j++)if(v[j]){
    if(piv[j]){let f=v[j];for(let k=j;k<n;k++)v[k]=mod(v[k]-f*piv[j][k]);}
    else{let f=inv[v[j]];for(let k=j;k<n;k++)v[k]=v[k]*f%5;
      piv[j]=v;rank++;break;}
   }
  }
  out.push(rank);
  rows=rows.map(v=>{const w=new Uint8Array(n);
   for(let i=0;i<n;i++)if(v[i]){
    const [x,y,yy,z,yz]=steps[i],q=v[i];
    w[x]=mod(w[x]+q);w[y]=mod(w[y]+(1-h)*q);w[yy]=mod(w[yy]-q);
    w[z]=mod(w[z]+g*q);w[i]=mod(w[i]-g*q);w[yz]=mod(w[yz]+h*q);
   }return w;
  });
 }return out;
}
const bad=[];
for(let g=0;g<5;g++)for(let h=0;h<5;h++){
 const r=replay(g,h,U);if(r.slice(0,5).join()!=="22,44,66,88,110")throw Error("prefix");
 if(r[5]!==125){
  if(r[5]!==124||replay(g,h,V)[5]!==125)throw Error([g,h,r]);
  bad.push([g,h].join(":"));
 }
}
if(bad.join()!=="0:3,1:1,1:3,1:4,2:2")throw Error(bad);
~~~
