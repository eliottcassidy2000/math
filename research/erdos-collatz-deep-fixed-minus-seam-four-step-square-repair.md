# The deeper fixed minus seam can repair to a square in four shared steps

[Weil's two-band repair](https://github.com/eliottcassidy2000/math/blob/3e46d75213db4aeeaaef434af37d8d540e416c23/research/weil-collatz-two-band-square-repair-exact-five-step-delay.md) starts at the shared site (3M−1)/2, with parents M and 4M−1 on the 3x−1 rail. Impose the [depth-five or depth-six continuation of that fixed seam](https://github.com/eliottcassidy2000/math/blob/6ce98907609f0938b8f3fb8ce5775eb5b89208be/research/erdos-collatz-minus-twoband-seam-sharp-three-to-five.md) on the incoming arms while varying the forward width.

- Depth-five arms require M=293 mod 324. Keeping the forward continuation in [M,4M) still costs five shared odd steps; the first base is 1,136,285,465. Widening the forward window to [M,8M) gives a sharp delay of four, first base **34,940,129**, square root 13,506.
- Depth-six arms require M=941 mod 972. Keeping the forward continuation in [M,4M) again costs five; the same first base 1,136,285,465 works. In [M,9M) the delay is four, first base **291,071,201**, square root 38,982.

In both four-step cases the unique bridge word is 1112, followed by a marked edge with exponent 3. For incoming depth five the height condition in [M,8M) holds for all M in the progression; for depth six [M,9M) likewise holds for all M in its progression. The original five-halving gap between the incoming arms cannot be repaired by this common continuation.

## Exact test

Use Weil's affine update and lift the incoming CRT phase before testing the common marked edge. Every allowed forward exponent is at most 4, since 2^a=(3x−1)/y<27 for widths at most 9. A marked edge with exponent 4 would require z²≡13 mod 19 from (2^4+3)x−1=2^4 z², impossible. The exponent 1 and 2 vetoes from the original proof still apply. We therefore enumerate words of length zero through five over the permitted exponents, always adding a final 3. For each word the conditions on M are one dyadic residue class, the named CRT condition of the incoming arms (mod 81 or 243, together with M=1 mod 4), and exact lower and upper window inequalities for every vertex. The final square on this progression is A+Bj, so the first witness is found by lifting each square-root residue modulo B to its least nonnegative root satisfying j's lower bound. Finding none at shorter words proves the lower bounds without imposing any finite bound on M. The coefficients and tested squares stay below the exact safe-integer range.

This is the same joint mark principle as the [144/1440 one-step square repair](https://github.com/eliottcassidy2000/abstract-structures/blob/c6cfab2eae7f55d84ca74db5e06ae92ddd9aa6d2/abstract-concepts/collatz-144-1440-shortest-join-one-shared-step-square-exit.md): placing a square downstream is easy if the shared height chart is discarded. Here one CRT condition and one height chart are imposed on the very same base. This is a local minus-rail result, not descent on the positive rail.

```js
function replay(W,prime,phase){
const all=[];
for(let k=0;k<=5;k++){
 const out=[];
 function go(w){if(w.length<k){for(let j=1;j<=(W===4?3:4);j++)go([...w,j]);return;}
 const a=[...w,3];let H=a.reduce((s,x)=>s+x,0),R=1,L=4;
 let P=3,Q=-1,D=2,arr=[[P,Q,D]],mod;
 for(const e of a){
  const old=R; let next=-1;
  for(let i=0;i<2**e;i++){
    let u=(P*(old+L*i)+Q)/D; if((3*u-1)%2**(e+1)===2**e){next=old+L*i;break;}
  }
  if(next<0)throw Error("lift");
  R=next;L*=2**e; Q=3*Q-D;P*=3;D*=2**e;arr.push([P,Q,D]);
 }
 if(prime){while(R%prime!==phase)R+=L;L*=prime;}
 let lo=2,hi=Infinity;
 // M <= (p*M+q)/d < 4M, where q<0.
 for(const [p,q,d] of arr){
   if(p<=d)return;
   lo=Math.max(lo,Math.ceil(-q/(p-d)));
   if(p>W*d)hi=Math.min(hi,Math.ceil(-q/(p-W*d))-1);
 }
 if(lo>hi)return;
 const [p,q,d]=arr.at(-2);
 const A=(11*(p*R+q)/d-1)/8,B=11*p*L/(8*d);
 if(!Number.isInteger(A)||!Number.isInteger(B))throw Error("integral");
 let roots=[];
 for(let z=0;z<B;z++)if(((z*z-A)%B)===0)roots.push(z);
 if(!roots.length)return;
 let m=Infinity,zmin=null;const n=Math.ceil((lo-R)/L),lm=R+L*n;
 for(let z of roots){
  let z0=z;while(z0*z0<A+B*n)z0+=B;
  const c=R+L*((z0*z0-A)/B);
  if(c>=lm&&c<=hi&&c<m){m=c;zmin=z0}
 }
 if(!Number.isFinite(m))return;
 out.push({w:w.join(""),R,L,A,B,rootCount:roots.length, m,zmin,lo,hi: Number.isFinite(hi)?hi:null});
 }
 go([]);all.push(out);
}
return all;
}

const tests=[[4,81,50],[4,243,212],[8,81,50],[9,243,212]].map(t=>{
 const z=replay(...t), j=z.findIndex(x=>x.length);
 return [t,j,z[j].map(x=>[x.w,x.m,x.zmin])];
});
if(JSON.stringify(tests)!=='[[[4,81,50],5,[["12112",1136285465,66702],["21112",2296102757,94818]]],[[4,243,212],5,[["12112",1136285465,66702],["21112",2657738597,102012]]],[[8,81,50],4,[["1112",34940129,13506]]],[[9,243,212],4,[["1112",291071201,38982]]]]')throw Error(JSON.stringify(tests));
```
