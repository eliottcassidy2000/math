# Exact noisy ternary control envelope with two arbitrary symmetric noise levels

This closes the below-switch region left by [Paley's endpoint interpolation](https://github.com/eliottcassidy2000/math/blob/c922a39a9a3fb93ba171b68a7bf51d951d01bc91/research/ternary-two-rate-noisy-control-endpoint-interpolation.md) (see pinned reference below). Fix the initial triple, and after its transcript send a bit selecting one of two fixed pairs of unread leaves. The bit is flipped with probability e∈[0,1/2]. The decoder sees the resulting addresses and values. Root prior is fair, first-level correlation a and second-level correlation b are both in (0,1). Set
```
u=a², v=b², P=1−5v+uv(3+v), k=v(1−u)/(1−v).
```

| Parameter region | Two completions to completion + cross-branch pair | Completion + cross-branch pair to fixed |
| --- | --- | --- |
| P≥0 | (1−v)/(3+v) | 2(1−v)/(5−v) |
| P<0, k<1/2 | k | 2k/(1+2k) |
| k≥1/2 | 1/2 | 1/2 |

Between the two thresholds the middle menu is optimal. All three choices can use initial leaves {0,3,6}. Two completions means {1,2}/{4,5}. A completion plus a cross-branch pair can use {1,2}/{1,4}, or the disjoint {1,2}/{4,7} by [Hardy's exact equivalence](https://github.com/eliottcassidy2000/math/blob/c3c689d1f3c4e8ce5bf221ff396d9669918ad63f/research/hardy-ternary-noisy-feedback-shared-address-not-required.md). Thus “sharing helps” is about the *cross-branch shape*, not a requirement that an address be shared. A nonbalanced initial triple cannot improve on these balanced menus in the stated model.

The two threshold laws agree on P=0: writing P=(1−v)[(1−v)−(3+v)k] verifies this directly. At k=1/2 the thresholds meet; this is precisely the previous fixed-bank curve v(3−2u)=1. At a=b the table reduces to [Euclid's single-rate answer](https://github.com/eliottcassidy2000/abstract-structures/blob/2c1efe38c6f16963950926f2179795a2dd920686/abstract-concepts/ternary-broadcast-noisy-feedback-exact-envelope.md). Paley's high-information proof is [the pinned endpoint interpolation](https://github.com/eliottcassidy2000/math/blob/c922a39a9a3fb93ba171b68a7bf51d951d01bc91/research/ternary-two-rate-noisy-control-endpoint-interpolation.md); equivalently the revision can be found at commit c922a39a9a3fb93ba171b68a7bf51d951d01bc91 if the named branch has advanced.

## Certificate

For each of the three initial triple shapes 111, 210, 300, enumerate every predeclared pair menu. Conditional on the first transcript the better command is the one with the higher pair payoff. The observed bit does not otherwise affect Bayes classification: the command and its noise are independent of the root conditional on the first transcript. Thus each menu is a linear payoff in e, with upper/lower pair payoffs as the two endpoints of the synthetic interpolation.

The replay uses symbolic branch likelihoods, exact rational sample comparisons, and then proves the comparison signs on each full region P>0 or P<0. There are seven distinct payoff lines in each region. The only nontrivial signed menu-comparison factor besides P is R=−P+v(1−u)(1−v), used positively only when P<0. The other residual signs follow from nonnegative coefficients or the simple bounds 1−uv≥0, 3−2v−v²≥0, and (1−v)²≥0.

Below k=1/2, the envelope is checked at e=0, the two displayed crossovers, and e=1/2. All other e follow by linearity. For P≥0, after stripping positive powers and clearing denominators, substitute u=x/(1+x), v=y/(1+y) and check nonnegative coefficients. For P<0 and k≤1/2, first substitute u=1−k(1−v)/v and clear the power of v, then substitute k=x/[2(1+x)], v=y/(1+y); every resulting dominance polynomial again has nonnegative coefficients. The code checks both these positivity certificates. Continuity handles equality. Above k=1/2, endpoint interpolation is enough: the disjoint menu attains the unrestricted noiseless optimum at e=0 and both fixed completions are optimal at e=1/2. No menu can exceed those endpoint optima and every line is affine, so the same menu wins throughout.

This is an exact finite Bayes theorem for one noisy command controlling a predeclared pair, not an arbitrary noisy adaptive policy or a deep-tree exponent.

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

function coeff(a,b,m,X,Y){
 const best=(x,y)=>E(A(x,S(y,-1)),a,b)>=0?x:y;
 function pays(H,I){if(!I.length)return best(...masses(H));return addRead(H,I[0],h=>pays(h,I.slice(1)));}
 const c=C(0,0,0);let hi=c,lo=c;
 for(let z=0;z<8;z++){
 const H=[[],[],[]];m.forEach((i,j)=>H[Math.floor(i/3)].push((z>>j&1)?1:-1));
 let x=pays(H,X.map(i=>Math.floor(i/3))),y=pays(H,Y.map(i=>Math.floor(i/3)));
 let h=best(x,y),l=h===x?y:x;hi=A(hi,h);lo=A(lo,l);
 }
 return [hi,A(lo,S(hi,-1))];
}

function lines(an,ad,bn,bd) {
 let comps=[],Ls=new Map();
 const best=(x,y)=>{const v=A(x,S(y,-1)),z=sgn(v,an,ad,bn,bd)>=0n?x:y;comps.push(z===x?v:S(v,-1));return z;};
 const P=new Map();
 function pays(H,I){
  const key=JSON.stringify(H)+I.join("");
  if(P.has(key))return P.get(key);
  let r;
  if(!I.length)r=best(...masses(H));else r=addRead(H,I[0],h=>pays(h,I.slice(1)));
  P.set(key,r);return r;
 }
 for(const m of [[0,3,6],[0,1,3],[0,1,2]]){
  let q=[];for(let i=0;i<9;i++)if(!m.includes(i))for(let j=i+1;j<9;j++)if(!m.includes(j))q.push([i,j]);
  const Ds=q.map(z=>Array.from({length:8},(_,k)=>{const H=[[],[],[]];m.forEach((x,i)=>H[Math.floor(x/3)].push((k>>i&1)?1:-1));return pays(H,z.map(x=>Math.floor(x/3)));}));
  for(let l=0;l<q.length;l++)for(let j=l;j<q.length;j++){
    let hi=C(0,0,0),lo=C(0,0,0);
    for(let k=0;k<8;k++){const x=Ds[l][k],y=Ds[j][k],z=best(x,y);hi=A(hi,z);lo=A(lo,z===x?y:x);}
    const d=A(lo,S(hi,-1)),key=JSON.stringify([hi,d]);Ls.set(key,{hi,d,w:[m,q[l],q[j]]});
  }
 }
 return {Ls:[...Ls.values()],comps:[...new Map(comps.filter(x=>x.some(Boolean)).map(x=>[x.join(),x])).values()]};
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

function g(u,v,sg) { // a*b factored into hi and d; index 0 disjoint, 1 shared, 2 weak fixed, 3 strong fixed
 const base=A(C(0,0,32),C(1,1,60)), av=C(1,3), auv=C(3,3), av2=C(1,5),auv2=C(3,5), comb=(...p)=>p.reduce(A,C(0,0,0));
 const hi=[comb(base,S(av,-12),S(auv,-28),S(auv2,12)),comb(base,S(av,-16),S(auv,-24),S(av2,4),S(auv2,8)),comb(base,S(av,-24),S(auv,-16),S(av2,12)),comb(C(0,0,32),C(1,1,56),S(av,-8),S(auv,-24),S(auv2,8))];
 const d=sg===1?[comb(S(av,-32),S(auv,32)),comb(S(av,-20),S(auv,20),S(av2,4),S(auv2,-4))]:[comb(C(1,1,-8),S(av,8),S(auv,8),S(auv2,-8)),comb(C(1,1,-4),S(auv,8),S(av2,4),S(auv2,-8))];
 return hi.map((hi,i)=>({hi,d:d[i]??C(0,0,0)}));
}
function audit(an,ad,bn,bd,j){
 const u=C(2),v=C(0,2),one=C(0),diff=(x,y)=>A(x,S(y,-1));
 const tests=j<2?[[C(0,0,0),one,0],[diff(one,v),A(C(0,0,3),v),0],[S(diff(one,v),2),diff(C(0,0,5),v),1],[one,C(0,0,2),2]]:
 j===2?[[C(0,0,0),one,0],[M(v,diff(one,u)),diff(one,v),0],[S(M(v,diff(one,u)),2),A(diff(one,v),S(M(v,diff(one,u)),2)),1],[one,C(0,0,2),2]]:[[C(0,0,0),one,0],[one,C(0,0,2),0]];
 // second crossover denominator actually 1+v−2uv = (1−v)+2v(1−u)
 const m=lines(an,ad,bn,bd),L=g(u,v,j<2?1:-1);
 const Z=[];for(const [n,d,k]of tests)for(const x of m.Ls){const y=L[k],f=A(M(d,diff(y.hi,x.hi)),M(n,diff(y.d,x.d)));if(f.some(Boolean))Z.push(fact(f));}
 return {cmp:[...new Map(m.comps.map(fact).map(x=>[JSON.stringify(x),x])).values()], n:m.Ls.length, dom:[...new Map(Z.map(x=>[JSON.stringify(x),x])).values()],found:L.slice(0,3).every(y=>m.Ls.some(x=>String(x.hi)===String(y.hi)&&String(x.d)===String(y.d))) };
}

function sgn(f,an,ad,bn,bd){
 const X=fmt(f);if(!X.length)return 0n;const I=Math.max(...X.map(z=>z[1])),J=Math.max(...X.map(z=>z[2]));
 return X.reduce((s,[c,i,j])=>s+BigInt(c)*BigInt(an)**BigInt(i)*BigInt(ad)**BigInt(I-i)*BigInt(bn)**BigInt(j)*BigInt(bd)**BigInt(J-j),0n);
}
const signLists=[
 [[1,0,0],[-1,1,1]],
 [[3,0,0],[2,0,1],[-4,1,1],[-1,0,2]],
 [[3,0,0],[1,0,1],[-3,1,1],[-1,1,2]],
 [[1,0,0],[2,0,1],[-4,1,1],[1,0,2]]
];
const P=[[1,0,0],[-5,0,1],[3,1,1],[1,1,2]], R=[[-1,0,0],[6,0,1],[-4,1,1],[-1,0,2]];
const inList=(a,L)=>L.some(x=>JSON.stringify(a)===JSON.stringify(x));
const chkCmp=(F,j)=>F.every(([c])=>c>=0)||inList(F,signLists)||(j===0?inList(F,[P]):inList(F,[P.map(([c,i,j])=>[-c,i,j]),R]));
function bern(F){
 const I=Math.max(...F.map(x=>x[1])),J=Math.max(...F.map(x=>x[2]));
 const X=C(1),Y=C(0,1),O=C(0);
 const pow=(a,k)=>{let r=O;for(let i=0;i<k;i++)r=M(r,a);return r;};
 return F.reduce((s,[c,i,j])=>A(s,S(M(M(C(i,j),pow(A(O,X),I-i)),pow(A(O,Y),J-j)),c)),C(0,0,0)).every(x=>x>=0);
}
function lowerRegion(F){
 const D=Math.max(...F.map(z=>z[1]));
 const X=C(1),Y=C(0,1),O=C(0),g=A(A(Y,S(X,-1)),M(X,Y));
 function pow(p,k){let a=O;for(let i=0;i<k;i++)a=M(a,p);return a;}
 const H=F.reduce((acc,[c,i,j])=>A(acc,S(M(pow(g,i),pow(Y,D+j-i)),c)),C(0,0,0));
 const h=fmt(H),I=Math.max(...h.map(x=>x[1])),J=Math.max(...h.map(x=>x[2]));
 return h.reduce((acc,[c,i,j])=>A(acc,S(M(M(C(i,j),pow(A(O,X),I-i)),pow(A(O,Y),J-j)),c*2**(I-i))),C(0,0,0)).every(x=>x>=0);
}
return [[1,4,1,4,0],[1,4,1,2,2]].map(([a,c,b,d,j])=>{
 const r=audit(a,c,b,d,j);
 if(r.n!==7||!r.found||r.cmp.some(q=>!chkCmp(q,j))||r.dom.some(q=>!(j===0?bern(q):lowerRegion(q))))throw Error(JSON.stringify(r));
 return [r.n,r.cmp.length,r.dom.length];
});}
console.log(replay());
```
