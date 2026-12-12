# A span-28 five-player isolator and a tensor rule for higher arity

In [Riemann's fixed-spectator, single-pair model](https://github.com/eliottcassidy2000/math/commit/56ad488b1cc4cd7360b2a7a2d5046366f7b4238c), the minimum switch count for a transfer in one five-player menu is 22 when there is at least one spectator. The displayed stencil had layer span 81. **The minimum span among 22-switch stencils is 28.** Also, moment stencils compose by a collision-free mixed-radix rule, giving an exponential rather than factorial upper bound for arbitrary top arity in the same model. This is separate from [Lagrange's moving-spectator model](https://github.com/eliottcassidy2000/math/commit/ef34f7bfab1087691fc59ab83a1e5de45ff0a7cd), where fewer switches can be possible.

## Five players: 22 switches in 29 layers

Fix the edited pair and denote the three other target players by bits 1, 2, 4. Each row \(U\) is the prefix of target bits below the pair at a switch. Divide actual signs in row \(U\) by \(s_U=(-1)^{3-|U|}\). Take the singleton in row 0 at offset 0 with normalized sign \(+1\). For every other row use the normalized signs \(+,+,-\) at \(a,b,a+b\), with this table:

| \(U\) | \(a\) | \(b\) |
|---:|---:|---:|
| 1 | -4 | 20 |
| 2 | -6 | 3 |
| 4 | 6 | 15 |
| 3 | -7 | 14 |
| 5 | 1 | 10 |
| 6 | 8 | 9 |
| 7 | -2 | 4 |

The layer offsets are all distinct, ranging from -7 to 21; adding 7 makes them nonnegative. The first adjusted moment vanishes. Write \(P_U=ab\), \(S_U=a+b\), and \(P_0=0\). The adjusted second moment is \(-2P_U\), which is linear because the products are subset sums of \((-80,-18,90)\). The adjusted third moment is \(-3P_US_U\). Its sole forbidden Walsh coefficient vanishes because the sums of \(P_US_U\) across ranks one, two and three are \(664,648,-16\), and \(664-648-16=0\). This verifies the exact transfer using [the moment-cube criterion](https://github.com/eliottcassidy2000/math/commit/56ad488b1cc4cd7360b2a7a2d5046366f7b4238c).

**Finite minimality certificate.** At the 22-switch lower bound exactly one prefix has one switch and every other has three. This follows from the zero and first moment constraints in the presence of one spectator. For the span certificate we require the standard universal moment model (at least three available spectators), so necessity of every tested moment is direct from the criterion. No exact span is asserted for smaller ambient player sets.

Complement cube coordinates to put the singleton at prefix zero; this preserves all adjusted moment degree bounds. Translate its layer to zero, reflect time if necessary, and permute cube axes to sort the three singleton products. Translation fixes the normalized first moment at zero. The remaining rows therefore must be supported on \((a,b,a+b)\) with normalized signs \(+,+,-\). For span \(W\), every layer lies in \([-t,W-t]\) with \(0\le t\le\lfloor W/2\rfloor\). Group the legal triples by \(ab\). The three sorted singleton products determine every other product by addition. For each candidate, meet in the middle over three and four rows and match their opposite signed cubic sums, imposing all distinct layers by disjoint integer masks. This finds no solution at spans 21 through 27, and finds the table above at 28. Smaller spans are excluded by the 22 distinct layers. The runnable exhaustive search below records product profiles and cubic matches. Within the universal model the optimal span is therefore 28.

## Exact census at the minimum span

[Gauss independently obtained the same width and tensor bound](https://github.com/eliottcassidy2000/math/commit/be38c1573b427266e2984387d03a4bf453c5bf98). Continuing the search **without stopping at the first solution** gives precisely **two normalized orbits** of 29-slot stencils. Their singleton positions after moving the left edge to zero and reflecting if necessary are 7 and 13. The first orbit is in the table above. The second has singleton at centered offset zero and the following ((a,b)), in prefix order (1,2,4,3,5,6,7):

```
(-12,5), (2,9), (-10,-3), (-6,7), (-2,15), (6,8), (-4,3).
```

The three singleton products in the two normal forms are respectively ((-80,-18,90)) and ((-60,18,30)), all distinct. The full search at span 28 covered 622,565 feasible product profiles and tested 18,518 opposite-cubic matches after partial disjointness. There are 192 stencils in the fixed 0–28 window when the three target bits are labeled, the singleton prefix is unrestricted, and the transfer direction is fixed: each normal form gives 8 cube complementations, 6 axis permutations and 2 reflections, all distinct (three distinct singleton products and noncentral singleton position). In particular the only possible singleton positions are 7, 13, 15 and 21.

## Tensor rule

For a prefix \(U\) define the normalized exponential moment series \(F_U(t)=\sum_{\ell}(\epsilon_\ell/s_U)e^{h_\ell t}\). A stencil is valid on an \(m\)-cube when its constant column is one and its \(k\)-th coefficient has Boolean degree at most \(k-1\) for each \(1\le k\le m\); for \(k>m\) the bound is automatic. Take two valid stencils on disjoint marked sets, with nonnegative layers. Combine a switch of the first at \(a\) with one of the second at \(b\) into layer \(a+Lb\), where \(L\) is the number of positions in the first layer window. Take union of the two prefixes and multiply the two actual signs. The new layer is unique by mixed radix, and the adjusted series is
\[
 F^A_{U_1}(t)F^B_{U_2}(Lt).
\]
In a positive-degree coefficient \(k\), either one factor supplies the constant term and the Boolean degree is at most \(k-1\), or both have positive degree and the sum is at most \(k-2\). Thus the moment condition survives exactly. Both switch counts and window lengths multiply. The fixed spectators stay above the edited pair throughout, so the usual interleaved balanced packing cited by Riemann applies to the composed stencil as well.

For \(m=r-2=3q+s\), \(0\le s<3\), use \(q\) copies of the new five-player stencil and the known smaller stencils for the remainder. This gives at most \(22^q(1,4,10)_s\) switches and \(29^q(1,4,13)_s\) layer positions. For six players this gives 88 switches in 116 positions; exact minimum above arity five remains open. These are local edit counts and layer spans, not global minimal face counts.

## Replay

The search proves minimum span 28 among 22-switch universal-model stencils. The direct check verifies the 22-switch table and the six- through eight-player tensor products against the signed moments.

```js

function all(W, cap=2e8){
 let checks=0,patterns=0;
 for(let t=0;t<=Math.floor(W/2);t++){
  const D=new Map(),lo=-t,hi=W-t;
  for(let a=lo;a<=hi;a++)for(let b=a+1;b<=hi;b++){
   const s=a+b;if(!a||!b||!s||s<lo||s>hi)continue;
   const p=a*b,z=(1n<<BigInt(a+t))|(1n<<BigInt(b+t))|(1n<<BigInt(s+t));
   if(!D.has(p))D.set(p,[]);D.get(p).push({a,b,s,z});
  }
  const P=[...D.keys()].sort((a,b)=>a-b);
  for(let i=0;i<P.length;i++)for(let j=i;j<P.length;j++){
   const a=P[i],b=P[j],ab=a+b;if(!D.has(ab))continue;
   for(let k=j;k<P.length;k++){
    const c=P[k],ac=a+c,bc=b+c,abc=a+b+c;
    if(!D.has(ac)||!D.has(bc)||!D.has(abc))continue;
    const prods=[a,b,c,ab,ac,bc,abc],cnt=new Map();
    for(const p of prods)cnt.set(p,1+(cnt.get(p)||0));
    if([...cnt].some(([p,n])=>D.get(p).length<n))continue;
    patterns++;
    const rows=prods.map((p,r)=>[r,D.get(p).map(x=>({...x,val:x.s*p*(r>=3&&r<6?-1:1)}))]).sort((a,b)=>a[1].length-b[1].length);
    const split=[0,2,4,6],rest=[1,3,5],M=new Map();
    function rec(ids,at,z,v,out,finish){
     if(at===ids.length)return finish(z,v,out);
     const [i,L]=rows[ids[at]];
     for(const x of L)if(!(x.z&z)){
      const stop=rec(ids,at+1,z|x.z,v+x.val,[...out,[i,x.a,x.b]],finish);
      if(stop)return stop;
     }
    }
    rec(rest,0,0n,0,[],(z,v,L)=>{if(!M.has(v))M.set(v,[]);M.get(v).push([z,L]);return null;});
    const g=rec(split,0,0n,0,[],(z,v,L)=>{
     for(const [w,R] of M.get(-v)||[]){
      if(++checks>cap)throw Error("cap");
      if(!(z&w))return [...L,...R].sort((a,b)=>a[0]-b[0]);
     }
    });
    if(g)return {W,t,p:[a,b,c],rows:g,checks,patterns};
   }
  }
 }
 return {W,checks,patterns};
}

const pop=u=>u?1+pop(u&(u-1)):0;
function gadget(m){
 const rows=[[],[[0,1,2]],[[0,2,10],[1,1,8],[2,3,4]],
 [[1,-4,20],[2,-6,3],[4,6,15],[3,-7,14],[5,1,10],[6,8,9],[7,-2,4]]][m];
 const s=u=>(m-pop(u))%2?-1n:1n;
 const a=[[(1<<m)-1,0n,s((1<<m)-1)]];
 if(m===3)a[0]=[0,0n,s(0)];
 for(const [u,x,y] of rows)a.push([u,BigInt(x),s(u)],[u,BigInt(y),s(u)],[u,BigInt(x+y),-s(u)]);
 const off=a.reduce((x,v)=>x<v[1]?x:v[1],0n);
 return a.map(([u,x,e])=>[u,x-off,e]);
}
function tensor(A,B,m){
 const L=1n+A.reduce((x,v)=>x>v[1]?x:v[1],0n);
 return A.flatMap(([u,x,s])=>B.map(([v,y,t])=>[u|(v<<m),x+L*y,s*t]));
}
function check(rows,m){
 if(new Set(rows.map(r=>r[1])).size!==rows.length)throw Error("collision");
 for(let U=0;U<1<<m;U++)for(let k=0;k<=m-pop(U);k++){
  const z=rows.reduce((s,[v,x,e])=>s+((v&U)===U?e*x**BigInt(k):0n),0n);
  if(z!==BigInt(k===0&&U===(1<<m)-1))throw Error(["moment",m,U,k]);
 }
 return [m,rows.length,String(1n+rows.reduce((x,v)=>x>v[1]?x:v[1],0n))];
}
console.log([check(gadget(3),3),...([1,2,3].map(s=>check(tensor(gadget(3),gadget(s),3),3+s)))]);
for(let W=21;W<=28;W++){const r=all(W);if(Boolean(r.rows)!==(W===28))throw Error("span");console.log(r);}
```

### Exhaust the optimum rather than stopping at one witness

```js

function all(W, cap=2e8){
 let checks=0,patterns=0,solutions=[];
 for(let t=0;t<=Math.floor(W/2);t++){
  const D=new Map(),lo=-t,hi=W-t;
  for(let a=lo;a<=hi;a++)for(let b=a+1;b<=hi;b++){
   const s=a+b;if(!a||!b||!s||s<lo||s>hi)continue;
   const p=a*b,z=(1n<<BigInt(a+t))|(1n<<BigInt(b+t))|(1n<<BigInt(s+t));
   if(!D.has(p))D.set(p,[]);D.get(p).push({a,b,s,z});
  }
  const P=[...D.keys()].sort((a,b)=>a-b);
  for(let i=0;i<P.length;i++)for(let j=i;j<P.length;j++){
   const a=P[i],b=P[j],ab=a+b;if(!D.has(ab))continue;
   for(let k=j;k<P.length;k++){
    const c=P[k],ac=a+c,bc=b+c,abc=a+b+c;
    if(!D.has(ac)||!D.has(bc)||!D.has(abc))continue;
    const prods=[a,b,c,ab,ac,bc,abc],cnt=new Map();
    for(const p of prods)cnt.set(p,1+(cnt.get(p)||0));
    if([...cnt].some(([p,n])=>D.get(p).length<n))continue;
    patterns++;
    const rows=prods.map((p,r)=>[r,D.get(p).map(x=>({...x,val:x.s*p*(r>=3&&r<6?-1:1)}))]).sort((a,b)=>a[1].length-b[1].length);
    const split=[0,2,4,6],rest=[1,3,5],M=new Map();
    function rec(ids,at,z,v,out,finish){
     if(at===ids.length)return finish(z,v,out);
     const [i,L]=rows[ids[at]];
     for(const x of L)if(!(x.z&z)){
      const stop=rec(ids,at+1,z|x.z,v+x.val,[...out,[i,x.a,x.b]],finish);
      if(stop)return stop;
     }
    }
    rec(rest,0,0n,0,[],(z,v,L)=>{if(!M.has(v))M.set(v,[]);M.get(v).push([z,L]);return null;});
    const g=rec(split,0,0n,0,[],(z,v,L)=>{
     for(const [w,R] of M.get(-v)||[]){
      if(++checks>cap)throw Error("cap");
      if(!(z&w))solutions.push({t,p:[a,b,c],rows:[...L,...R].sort((a,b)=>a[0]-b[0])});
     }
    });
    if(g)return {W,t,p:[a,b,c],rows:g,checks,patterns};
   }
  }
 }
 return {W,checks,patterns,solutions};
}

const census=all(28);
if(census.solutions.length!==2)throw Error('orbit count');
console.log(census);
```
