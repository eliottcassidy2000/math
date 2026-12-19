# The early one-bit policy is fully Bayes-optimal for two arbitrary symmetric noise levels

The [two-level gain formula](https://github.com/eliottcassidy2000/math/blob/d7eb70ba521465de9cfd5b569edcca43573da73e/research/littlewood-ternary-five-read-gain-with-two-noise-levels.md) compared the early one-bit policy with every fixed five-read bank. The remaining question is now settled: on the depth-two ternary tree, with independent symmetric correlations a on the first level and b on the second, the same policy also beats or ties **every adaptive five-query policy** for all 0<a,b<1. No additional choice based on the fourth outcome helps.

The exact optimal success probability is
```
1/2 + (60ab − 12ab³ − 28a³b³ + 12a³b⁵)/64.
```
The gain over the best fixed choice is therefore the previously computed formula, now also the unrestricted adaptive gain. The fixed bank switches at b²(3−2a²)=1; the adaptive numerator does not switch.

## Finite polynomial certificate

Leaf histories are exchangeable inside each branch. The state records the sorted three branch histories. For five queries the terminal value is the larger unnormalized root likelihood numerator. At a nonterminal state sum the two optimal continuation numerators for each possible branch and take the largest. All polynomials share the terminal denominator 64. The early one-bit policy first reads once per branch and finishes a majority branch. Its Bayes decision and score are computed directly.

Put u=a² and v=b². The certificate stores integers indexed by powers of a,b, removes positive monomials and powers of (1−u),(1−v) from each option difference, and divides by a positive integer gcd. Every residual has nonnegative coefficients, or is among:
```
1−uv,
3+2v−4uv−v²,
3+v−3uv−uv²,
1+2v−4uv+v²,
±[1−5v+uv(3+v)].
```
The first is positive in the open square. The next two are at least (1−v)(3+v); the fourth is at least (1−v)². Only the last sign can change. On each side of that curve, one exact rational probe chooses the candidate continuation; replay then certifies *every* difference, proving it simultaneously for the entire region. Equality on the curve follows by continuity of the finite recursion. The chosen policy's numerator is exactly the same in both regions. This is the nine-leaf, five-query theorem, not a larger-tree or asymptotic claim.

This is a useful contrast with the [Gilbreath accepting-path problem](./littlewood-gilbreath-exact-fifteen-pin-frontier-inverse.md): if accepted inputs share every observation, adaptive discrimination reduces to a fixed bank; here the early majority membership is an actual informative branch of the decision tree.

```js
function replay(){

const C=(i,j=0,c=1)=>{const a=Array(128).fill(0);a[i+16*j]=c;return a;};
const A=(a,b)=>a.map((x,i)=>x+b[i]);
const S=(a,k)=>a.map(x=>x*k);
const M=(a,b)=>{const o=C(0,0,0);a.forEach((x,i)=>{if(x)b.forEach((y,j)=>{if(y)o[i+j]+=x*y;});});return o;};
const E=(a,u,v)=>a.reduce((z,c,i)=>z+c*u**(i%16)*v**(i>>4),0);
const fmt=a=>a.flatMap((v,i)=>v?[[v,i%16,i>>4]]:[]);
const init=[[],[],[]];
const shift=(S,i,j)=>S.map((a,k)=>i===k?[...a,j]:a);
function masses(H) {
 return [-1,1].map(r=>H.reduce((x,h)=>{
  let e=C(0),o=C(0,0,0);
  for(let m=1;m<(1<<h.length);m++){let c=0,v=1;for(let j=0;j<h.length;j++)if((m>>j)&1){c++;v*=h[j];}
   if(c&1)o=A(o,C(1,c,v*r));else e=A(e,C(0,c,v));
  }return M(x,A(e,o));},C(0)));
}
const addRead=(H,i,f)=>A(f(shift(H,i,-1)),f(shift(H,i,1)));
function evalFixed(L,big) {
 function f(H,L){if(!L.length){
  const m=masses(H), z=H.map(a=>a.reduce((s,x)=>s+x,0));
  let D=0;
  if(H[0].length===3&&H[1].length===2){D=Math.abs(z[0])>Math.abs(z[1])?z[0]:z[1];}
  else if(H[0].length===3){D=z[1]+z[2]+Math.sign(z[0]);if(big&&Math.abs(z[0])===3)D=z[0];}
  else {D=z[0]+z[1]+z[2];}
  return m[+(D>0)];
 }return addRead(H,L[0],H2=>f(H2,L.slice(1)));}
 return f(init,L);
}
function evalOne(){
 function f(H,k){if(k<3)return addRead(H,k,H2=>f(H2,k+1));const marks=H.map(a=>a[0]),maj=Math.sign(marks.reduce((s,x)=>s+x,0)),i=marks[0]===maj?0:1;
  return addRead(H,i,H2=>addRead(H2,i,H3=>{
   const z=H3[i].reduce((s,x)=>s+x,0), [j,k]=[0,1,2].filter(x=>x!==i),D=Math.sign(z)+H3[j][0]+H3[k][0];
   return masses(H3)[+(D>0)];
  }));
 }
 return f(init,0);
}

function run(an,ad,bn,bd){
 const M0=new Map(),cmp=[];
 const pick=q=>{let z=q[0];for(const a0 of q)if(es(A(a0,S(z,-1)),an,ad,bn,bd)>0n)z=a0;cmp.push(...q.map(a0=>A(z,S(a0,-1))));return z;};
 function rec(H,k){
   H=H.map(h=>h.slice().sort()).sort((a,b)=>a.join().localeCompare(b.join()));const key=JSON.stringify(H)+k;
   if(M0.has(key))return M0.get(key);const val=!k?pick(masses(H)):pick(H.flatMap((h,i)=>h.length<3?[addRead(H,i,H2=>rec(H2,k-1))]:[]));
   M0.set(key,val);return val;
 }
 return {opt:rec(init,5),U:evalOne(),cmp:[...new Map(cmp.map(x=>[x.join(),x])).values()].filter(x=>x.some(Boolean))};
}
function trim(z){while(z.length>1&&!z.at(-1))z.pop();return z;}
function fact(x){
 let out=fmt(x),i=Math.min(...out.map(x=>x[1])),j=Math.min(...out.map(x=>x[2])),P=[[0]];for(const [c,p,q]of out){const k=(p-i)/2,l=(q-j)/2;if(k%1||l%1)throw Error("parity");while(P.length<=l)P.push([0]);P[l][k]=c;}
 P=P.map(r=>Array.from({length:r.length},(_,i)=>r[i]??0));
 while(P.every(r=>r.reduce((s,x)=>s+x,0)===0))P=P.map(r=>{if(!r.some(Boolean))return [0];r=trim(r.slice());let t=0;return r.slice(0,-1).map(x=>t+=x);});
 let w=Math.max(...P.map(r=>r.length));P=P.map(q=>Array.from({length:w},(_,i)=>q[i]??0));
 while(Array.from({length:w},(_,i)=>P.reduce((s,r)=>s+r[i],0)).every(x=>!x)){let T=Array(w).fill(0);P=P.slice(0,-1).map(r=>r.map((x,i)=>T[i]+=x));}
 let v=P.flatMap((r,j)=>r.flatMap((x,i)=>x?[[x,i,j]]:[])), g=v.map(x=>Math.abs(x[0])).reduce((a,b)=>{while(b)[a,b]=[b,a%b];return a;});return v.map(([c,i,j])=>[c/g,i,j]);
}

function es(C,an,ad,bn,bd){
 const marks=fmt(C);if(!marks.length)return 0n;
 const A=Math.max(...marks.map(x=>x[1])),B=Math.max(...marks.map(x=>x[2]));
 return marks.reduce((s,[c,i,j])=>s+BigInt(c)*BigInt(an)**BigInt(i)*BigInt(ad)**BigInt(A-i)*BigInt(bn)**BigInt(j)*BigInt(bd)**BigInt(B-j),0n);
}
const ok=(f,side)=>{
 if(f.every(([c])=>c>=0))return true;
 return ({
    '[[1,0,0],[-1,1,1]]':3,
    '[[3,0,0],[2,0,1],[-4,1,1],[-1,0,2]]':3,
    '[[3,0,0],[1,0,1],[-3,1,1],[-1,1,2]]':3,
    '[[1,0,0],[2,0,1],[-4,1,1],[1,0,2]]':3,
    '[[1,0,0],[-5,0,1],[3,1,1],[1,1,2]]':1,
    '[[-1,0,0],[5,0,1],[-3,1,1],[-1,1,2]]':2
 })[JSON.stringify(f)]&side;
};
return [[1,2,1,4,1],[1,2,1,2,2]].map(([an,ad,bn,bd,side])=>{
 const r=run(an,ad,bn,bd);
 if(String(r.opt)!==String(r.U))throw Error("different");
 if(r.cmp.some(c=>!ok(fact(c),side)))throw Error(JSON.stringify(r.cmp.map(fact).filter(x=>!ok(x,side))));
 return [r.cmp.length,fmt(r.U)];
});

}
console.log(replay());
```
