# Exact transient decoding for the even norm-circle register

Extend [Hadamard's even-degree 2-adic clock](https://github.com/eliottcassidy2000/math/blob/2d4194ad28735faabfa460720ac479ee5b41eb70/05-knowledge/results/hadamard_even_norm_circle_defect_exact_2adic_clock_20261212.md). At k bits, the joint triple of collision counts has **exactly 2^k+k−1 distinct states over all positive r**, including the transient. Every r<k is decoded exactly. For k odd, the single exceptional r=k is not a new residue state: it aliases the stable phase k+2^(k−1) modulo 2^k.

From the displayed formulas in Hadamard's note, the contrast cancels the ordinary correction and the c_r component:
```
C0(r) − C2(r) + 2 = −(−2)^r.
```
Therefore a nonzero residue of this contrast modulo 2^k has valuation exactly r, so all r<k are distinct and none can match a recurrent triple. At r≥k the contrast is zero. For even k the recurrent law already holds there. For odd k only r=k needs a separate check: c_r=0 and the outside supersingular corrections are +2^(k−1) and −2^(k−1), equal modulo 2^k, while the middle correction vanishes. This is precisely the recurrent triple with z replaced by z+2^(k−1); the register's 2-adic isometry identifies this with r advanced by half a period. The k=1 case follows by the same formulas. The periodic law visits every recurrent triple, giving the exact state count.

Thus the three residues jointly keep the transient clock until it is too small to register, but at odd precision the last transient is indistinguishable from one specified late phase. This is a collision count for one-point norm data, not a simultaneous insertion result.

```js

for(let k=1;k<=12;k++){
 const s=1<<k, mod=s<<3;
 const alpha=Array.from({length:mod/2},(_,i)=>1+2*i).find(x=>(x*x+x+2)%mod===0),a=alpha*alpha&(mod-1);
 if(alpha===undefined)throw Error("Hensel");
 let v=1,zs=[];for(let r=0;r<s;r++){zs.push(((1-v)&(mod-1))>>3);v=v*a&(mod-1);}
 const seen=new Set;let p=1;
 const T=[-1,-2,2,0].map(b=>[b,2,b&(mod-1)]);
 for(let m=0;m<=2*(k+2*s);m++){
  if(m>0&&m%2===0){
   let r=m/2;const [a,b,c,d]=T.map(x=>x[1]),N=p-4,H=-d-4,J=-a-b-c-3;
   const V=[N+2*H+J,2*(N-J),N-2*H+J].map(x=>(x&(mod-1))>>3);
   seen.add(V.join());
   const dif=(V[0]-V[2]+2)&(s-1);
   if(r<k){
    if(dif!==((-((-2)**r))&(s-1)))throw Error([k,r,dif]);
   }else{
    let rp=(r+(r===k&&(k&1)?s>>1:0))&(s-1),z=zs[rp];
    if(dif||V[0]!==((z-2)&(s-1))||V[1]!==((-2*z)&(s-1))||V[2]!==z)throw Error([k,r,V,rp,z]);
   }
  }
  for(const w of T)[w[1],w[2]]=[w[2],(w[0]*w[2]-2*w[1])&(mod-1)];p=(p<<1)&(mod-1);
 }
 if(seen.size!==s+k-1)throw Error([k,seen.size]);
}
console.log("all aliases agree through 12 bits");
```
