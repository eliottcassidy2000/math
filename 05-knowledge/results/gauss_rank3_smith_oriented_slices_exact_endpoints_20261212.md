# Exact rank-three Smith slices when the relay order is remembered

There are three lanes with nonnegative unit-loss counts \(a,b,c\), and one use each of the adjacent shears \(1\to2\) and \(2\to3\), of costs \(t,s\). All unit losses may interleave freely. Forward means the \(1\to2\) shear occurs first in time. Write \(k\) for the smallest Smith exponent and \(\ell\) for the sum of the smallest two. This gives closed endpoints for \(\ell\) at fixed \(k\), **separately for each shear order**. In particular the forward order alone has holes of arbitrarily large width. This sharpens the order-forgetting interval in [Euclid's parallel rank-three spectrum](https://github.com/eliottcassidy2000/math/commit/d1af5c3ffd77e2605ad0d632c5e98890b3f2d700) and includes the [specialized joint hole](https://github.com/eliottcassidy2000/math/commit/9dd16ff12c56fc9ba72452879e33384ff79bf342).

## Data that survive the interleaving

Let \(x,y\) be the costs of the single crossings \(1\to2\) and \(2\to3\). They satisfy \(t\le x\le t+a+b\) and \(s\le y\le s+b+c\). In forward order the additional constraint is \(x+y\ge t+s+b\); in reverse it is \(x+y\le t+s+a+b+c\).

These bounds are sufficient. Write \(X=x-t,\ Y=y-s\). In forward order the \(b\) middle-lane losses split into \(\alpha,\beta,\gamma\) before, between, and after the two shears. Thus \(X=u+b-\alpha,\ Y=v+b-\gamma\), where \(0\le u\le a\) and \(0\le v\le c\) are the contributing external-lane losses. Take \(X'=\min(X,b),Y'=\min(Y,b)\), then \(\alpha=b-X',\gamma=b-Y'\). The forward bound gives \(\alpha+\gamma\le b\); take \(u=X-X',v=Y-Y'\). In reverse order \(X=u+\gamma,\ Y=v+\alpha\). Choose \(\gamma=\max(0,X-a),\alpha=\max(0,Y-c)\); the rectangle and reverse diagonal bound give \(\alpha+\gamma\le b\). These assignments can all be scheduled.

In forward order the long entry has cost \(x+y-b\), and the matching two-by-two minor cancels exactly: the two monomials have identical valuation and identical gain. In reverse order there is no long entry, so the corresponding minor has cost \(x+y\). Put \(m=\min(a,b,c)\), \(d=\min(a+b,a+c,b+c)\). The formulas are
\[
\begin{array}{c|cc}
 & k & \ell\\
 \text{forward} & \min(m,x,y,x+y-b) & \min(d,a+y,c+x)\\
 \text{reverse} & \min(m,x,y) & \min(d,a+y,c+x,x+y).
\end{array}
\]
They hold over every residue field with unit shear gains. The complete ordered Smith list is \((k,\ell-k,a+b+c-\ell)\).

## Closed slices, with order retained

There are no points for \(k<\min(m,t,s)\) or \(k>m\). Set \(x_0=\max(t,k),y_0=\max(s,k)\).

* At \(k=m\), the forward slice is the integer interval \([\min(d,a+y_0,c+x_0),d]\). The reverse interval has the same upper endpoint and lower endpoint \(\min(d,a+y_0,c+x_0,x_0+y_0)\).
* At \(k<m\), the reverse slice is the union of these intervals, taking an interval only under the stated condition:
\[
\begin{array}{c|c}
 k\ge t & [\min(d,a+y_0,c+k,k+y_0),\ \min(d,c+k)]\\
 k\ge s & [\min(d,a+k,c+x_0,x_0+k),\ \min(d,a+k)] .
\end{array}
\]
If both exist they intersect.
* At \(k<m,\ k<t+s\), the forward slice consists **only** of \(\min(d,c+k)\) if \(k\ge t\) and \(\min(d,a+k)\) if \(k\ge s\). Both may occur, with nothing between them.
* At \(k<m,\ k\ge t+s\), the forward slice is the integer interval
\[
 \left[
  \min(d,a+k,c+k),\
  \min\!\left(d,\max\left\{k+\max(a,c),\left\lfloor\frac{a+c+b+k}{2}\right\rfloor\right\}\right)
 \right].
\]

To prove the formulas, at \(k=m\) use monotonicity: each coordinate can attain its individual lower bound in the forward strip; both attain them together in the reverse strip. The common point \(x=t+a,\ y=s+b+c\) has \(\ell=d\). These feasible strips are lattice connected using coordinate steps and diagonal steps of constant sum. Each step changes \(\ell\) by at most one. For \(k<m\) the reverse slice is on one or both axes \(x=k,y=k\); when both axes exist they meet at \((k,k)\). On each axis the displayed endpoint formula follows by ranging the other variable from its lower bound to its full individual upper bound (the reverse diagonal bound does not shorten it since \(k\le a,c\)).

In forward order at \(k<t+s\) the long entry cannot equal \(k\). On \(x=k\), the forward cut forces \(a+y\ge a+b+(t+s-k)>d\), so \(\ell=\min(d,c+k)\); similarly on the other axis. At \(k\ge t+s\), the additional equality \(x+y=b+k\) joins the two axes at \((k,b)\) and \((b,k)\), both feasible. The axis upper values are \(\min(d,c+k)\) and \(\min(d,a+k)\). On the connecting diagonal segment, maximize \(\min(a+y,c+x)\) by the nearest integer balance; after capping by \(d\le a+b,b+c\), the result is \(\min(d,\lfloor(a+c+b+k)/2\rfloor)\). The same unit-step reasoning gives the entire interval.

For an arbitrarily wide prescribed-order hole, take \(a=2,\ b=c=M+2,\ t=s=1\) with \(M\ge2\), and fix \(k=1\). In forward order \(\ell\) takes exactly **3 and \(M+3\)**. Reverse order supplies every integer between them. Thus filling the conditional interval by allowing both orders is real additional freedom, not an innocuous way to forget the chart order.

## Exact replay (Node.js)

Checks the closed formulas against both feasible strips at all 32,768 boards with inputs 0 through 7, including 82,944 values of the first exponent.

~~~js
function spec(a,b,c,t,s){
 const m=Math.min(a,b,c),d=Math.min(a+b,a+c,b+c),F=new Map(),R=new Map();
 for(let X=0;X<=a+b;X++)for(let Y=0;Y<=b+c;Y++){
  const x=t+X,y=s+Y;
  if(X+Y>=b){const k=Math.min(m,x,y,x+y-b),l=Math.min(d,a+y,c+x);if(!F.has(k))F.set(k,new Set());F.get(k).add(l);}
  if(X+Y<=a+b+c){const k=Math.min(m,x,y),l=Math.min(d,a+y,c+x,x+y);if(!R.has(k))R.set(k,new Set());R.get(k).add(l);}
 }
 return{F,R};
}
function formula(a,b,c,t,s,k){
 const m=Math.min(a,b,c),d=Math.min(a+b,a+c,b+c);
 if(k<Math.min(m,t,s)||k>m)return {F:[],R:[]};
 const F=[],R=[];
 const x0=Math.max(t,k),y0=Math.max(s,k);
 if(k===m){
  F.push([Math.min(d,a+y0,c+x0),d]);
  R.push([Math.min(d,a+y0,c+x0,x0+y0),d]);
 }else{
  if(k>=t)R.push([Math.min(d,a+y0,c+k,k+y0),Math.min(d,c+k)]);
  if(k>=s)R.push([Math.min(d,a+k,c+x0,x0+k),Math.min(d,a+k)]);
  if(k<t+s){
   if(k>=t)F.push([Math.min(d,c+k),Math.min(d,c+k)]);
   if(k>=s)F.push([Math.min(d,a+k),Math.min(d,a+k)]);
  }else{
   F.push([Math.min(d,a+k,c+k),Math.min(d,Math.max(k+Math.max(a,c),Math.floor((a+c+b+k)/2)))]);
  }
 }
 return{F,R};
}
let checked=0,slices=0;
for(let a=0;a<=7;a++)for(let b=0;b<=7;b++)for(let c=0;c<=7;c++)
 for(let t=0;t<=7;t++)for(let s=0;s<=7;s++){
  const x=spec(a,b,c,t,s);checked++;
  for(let k=0;k<=Math.min(a,b,c);k++){
   slices++;const v=formula(a,b,c,t,s,k);
   for(const order of ["F","R"]){
    const p=new Set(v[order].flatMap(([l,h])=>Array.from({length:h-l+1},(_,i)=>l+i)));
    const q=x[order].get(k)??new Set;
    if(p.size!==q.size||[...p].some(j=>!q.has(j)))throw Error("slice mismatch");
   }
  }
 }
console.log({checked,slices});
~~~
