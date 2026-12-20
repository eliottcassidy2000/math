# An exact line ledger for the six-site cubic span census

[Gauss’s fixed-span wheel law](https://github.com/eliottcassidy2000/math/commit/81cd40aa6fbe75446d0288774df73e083368eaaa) counts oriented admissible cubic six-site escapes at span \(10n\) to leading order. The error can be resolved with a finite rational line ledger. For \(A(n)\) as in that law, let \(c_n=1/5+\mathbf1_{5\mid n}/100\). Then
\[
 A(n)=c_n n^2+\ell(n)n+b(n),
\]
with periodic rational \(\ell,b\), computable by the exact procedure below, and
\[
 \operatorname{mean}(\ell)=-\frac{23700563}{3780000}.
\]
In particular subtracting the proper periodic **quadratic** term first gives
\(\sum_{n\le T}[A(n)-c_n n^2]=-23700563\,T^2/7560000+O(T)\).
The result counts shapes; it does not count actual prime occurrences.

## Exact pieces rather than an opaque exceptional-plane error

Use the half-gaps \((n+2\epsilon r,n+\epsilon(r-q),n-\epsilon q,n-\epsilon r,n+2\epsilon(q-r))\) and the two open domains from Gauss’s note. For each deletion and each of the 64 formal absolute-value sign tapes, store the homogeneous planes given by a cell form or a pair difference. The [feasible-chamber check](https://github.com/eliottcassidy2000/math/commit/820b9025856ecd51c00c2c10423015fac1ee5731) excludes an identically bad open chamber.

On \(n=1\) slice each formal plane by the domain; sort along the resulting line all its intersections with other planes or domain walls. Test one rational point between consecutive intersections, now using **actual** absolute differences in all six deletion boards. All cell signs and pair comparisons are constant on this subinterval because every possible crossing was in the arrangement. Merge adjacent bad intervals, close endpoints in the open domain, and test the rational intersections themselves. At each bad point record \(1\) minus its multiplicity in the retained segments. This is exact inclusion-exclusion without allowing disconnected cells from incompatible sign tapes to contaminate each other.

The ledger has 90 convex lines giving 92 segments, 61 concave lines giving 61 segments, and respectively 599 and 362 nonzero point corrections. There are no isolated bad points off those segments. The first nonzero section is \(n=17\), with four convex shapes and no concave ones. All sections through \(n=115\) were checked independently by direct positive-gap and board enumeration.

## Count on a line by one modular floor sum

For line \(a_0 n+a_1q+a_2r=0\), let \(g=\gcd(a_1,a_2)\) and choose Bezout coefficients. At integral \(n\) the integer points exist only if \(g\mid-a_0n\). Then they are one translate of the step \((a_2/g,-a_1/g)\), with integer parameter \(t\). Each segment gives an ordinary rational interval for \(t\), open at domain walls and closed at internal endpoints. Test \(t\bmod15\) by the two wheel tests and count that residue in the interval by floors. A primitive integer point ray \((n_0,q_0,r_0)\) contributes its stored correction exactly if \(n_0\mid n\) and its scaled point passes the wheel. Thus at each \(n\) there are only a fixed number of interval and point operations. The two-dimensional raw wheel lattice count has a short exact form too: in the triangular chamber sum residue-wise arithmetic progressions in \(q\); in the square coordinates \((r,q-r)\) take products of residue counts.

Rational dilation with a congruence filter gives a quasipolynomial. Concretely each point, segment, or triangulated domain cone has primitive integer rays on its vertices; use steps 15 times those rays and a finite fundamental-parallelepiped residue census. Each generating denominator is \(1-t^{15 n_0}\) on a ray of height \(n_0\), with an open-face difference when required. The ray heights in this ledger together with the raw domains are at most 109; the lcm formula gives a valid period bound, not a minimal period claim.

## Average the codimension-one cost before imposing the point corrections

An interval on the indicated line has a ratio-coordinate width \(w\) along one of \(q/n,r/n\), and let \(h>0\) be the corresponding absolute coordinate of the primitive integer step. Without wheels, its parameter length is \(nw/h\). Over \(n\bmod 15g\) and \(t\bmod15\), count the admissible residue pairs \((n,t)\) by the Bezout chart. If this count is \(M\), the average linear coefficient from the segment is \(Mw/(225gh)\). Endpoint openness is immaterial to this coefficient. Point corrections affect only the bounded term.

The convex and concave losses average respectively \(13990003/3780000\) and \(203179/94500\) in the linear coefficient. The raw lattice domains have periodic coefficient of period dividing 30; differencing the exact raw counts at \(n+30,n\) after subtracting the quadratic term, then averaging the 30 residues, gives \(-377/900\). Subtract the two line losses to get the result. This separates the effect of the wheel, the straight collision cuts, and their named pair intersections.

The line and point distinction is the fixed-span version of the [four-prime exact carry veto](https://github.com/eliottcassidy2000/math/commit/d5c3fded141ae21ea30abd9598a80b81e684cea1), with the [Schläfli page closure](https://github.com/eliottcassidy2000/math/commit/b22348a81224148955dcaf12e535776fbb1dbbd2) suggesting deduplication only after keeping the named intersections, and the [Chan–Pak fixed-short ledger](https://github.com/eliottcassidy2000/math/blob/d04e2df7303383763f10870c42d265967b770203/05-knowledge/results/chanpak_vitali_short_fiber_capacity_20261209.md) motivating conditioning on the physical span before averaging.

## Exact replay (integer geometry at the tested sizes)

```js

const g=(a,b)=>b?g(b,a%b):Math.abs(a),pr=a=>{let d=a.reduce(g,0)*Math.sign(a.find(x=>x)||1);return d?a.map(x=>x/d):a;};
const add=(a,b)=>a.map((x,i)=>x+b[i]),sub=(a,b)=>a.map((x,i)=>x-b[i]),sc=(a,s)=>a.map(x=>x*s),dot=(a,b)=>a.reduce((z,x,i)=>z+x*b[i],0),
cr=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
function forms(e){
 const gForm=[[1,0,2*e],[1,-e,e],[1,-e,0],[1,0,-e],[1,2*e,-2*e]],pts=[[0,0,0]];
 for(const G of gForm)pts.push(add(pts.at(-1),G));
 const out={};
 for(let d=0;d<6;d++)for(let s=0;s<64;s++){
 const Y=pts.filter((a,i)=>i!==d);let v=Y.slice(1).map((x,i)=>sub(x,Y[i])),I=0;
 const cells=v.slice();while(v.length>1){v=v.slice(1).map((x,i)=>sc(sub(x,v[i]),(s>>I++&1)?1:-1));cells.push(...v);}
 for(let i=0;i<cells.length;i++)for(let j=-1;j<i;j++){const a=pr(j<0?cells[i]:sub(cells[i],cells[j]));if(a.some(Boolean))out[a.join()]=a;}
 }
 return [pts,Object.values(out)];
}
function build(e){
const [P,F]=forms(e);
const B=e===1?[[0,0,1],[0,1,-1],[1,-1,0]]:[[0,0,1],[0,1,-1],[1,0,-2],[1,-2,2]];
const ok=(x,strict)=>x[0]>0&&B.every(b=>dot(x,b)>=(strict?1:0));
const bad=x=>{const y=P.map(a=>dot(a,x));for(let i=0;i<6;i++){const z=y.filter((a,j)=>i!==j);let row=z.slice(1).map((v,j)=>v-z[j]),S=row.slice();while(row.length>1){row=row.slice(1).map((v,j)=>Math.abs(v-row[j]));S.push(...row);}
if(S.some(v=>v<=0)||new Set(S).size!==10)return true;
}return false;};
const L=[],V={};
for(const a of F){let section={};for(const b of [...F,...B]){const x=pr(cr(a,b));if(ok(x,false))section[x.join()]=x;}
const W=Object.values(section);const dim=(a[2]===0?2:1);
W.sort((x,y)=>x[dim]*y[0]-y[dim]*x[0]);const S=[];
for(let j=1;j<W.length;j++){const x=add(W[j-1],W[j]);if(ok(x,true)&&bad(x))S.push([W[j-1],W[j]]);}
if(S.length)L.push([a,S]);
for(const x of W)if(ok(x,true)&&bad(x))V[x.join()]=x;
}
return {e,F:F.length,lines:L,points:Object.values(V),S:L.reduce((z,q)=>z+q[1].length,0)};
}
function merge(B){
 const merged=B.lines.map(([a,S])=>{const W=[];for(const [x,y] of S){if(W.length&&W.at(-1)[1].join()===x.join())W.at(-1)[1]=y;else W.push([x.slice(),y.slice()]);}return [a,W];});
 const V=[];for(const x of B.points){let c=0;for(const [a,S] of merged)if(dot(x,a)===0){const d=a[2]===0?2:1;for(const [u,v] of S)if(x[d]*u[0]>=u[d]*x[0]&&x[d]*v[0]<=v[d]*x[0])c++;}
 if(c!==1)V.push([x,1-c]);}
 return {e:B.e, lines:merged, events:V};
}

const mod=(x,p)=>(x%p+p)%p;
function good(P,n,q,r){return [3,5].every(p=>new Set(P.map(a=>mod(dot(a,[n,q,r]),p))).size<p);}
function raw(e,n){
const [P]=forms(e);let s=0;
if(e===1){for(let q=1;q<=15;q++)for(let r=1;r<=15;r++){
 if(!good(P,n,q,r))continue;const J=Math.floor((n-1-q)/15),v=Math.floor((q-1-r)/15)+1;
 if(J>=0)s+=(J+1)*v+J*(J+1)/2;
}}else{const m=Math.floor((n-1)/2);for(let r=1;r<=15;r++)for(let t=1;t<=15;t++)if(good(P,n,r+t,r))s+=Math.max(0,Math.floor((m-r)/15)+1)*Math.max(0,Math.floor((m-t)/15)+1);}
return s;
}
function bez(a,b){if(b===0)return [Math.abs(a),Math.sign(a),0];const [d,s,t]=bez(b,a%b);return [d,t,s-Math.trunc(a/b)*t];}
const gg=(a,b)=>b?gg(b,a%b):(a<0n?-a:a),frac=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);const g=gg(n,d)*(d<0n?-1n:1n);return [n/g,d/g];};
const plus=(a,b)=>frac(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),times=(a,b)=>frac(a[0]*b[0],a[1]*b[1]);
function structural(e, n, Q){
const B=e===1?[[0,0,1],[0,1,-1],[1,-1,0]]:[[0,0,1],[0,1,-1],[1,0,-2],[1,-2,2]];
const P=forms(e)[0];
let sum=0;
for(const [A,W] of Q.lines){
const [g,c,d]=bez(A[1],A[2]), rhs=-A[0]*n;if(rhs%g)continue;
const b=[n,c*(rhs/g),d*(rhs/g)],didx=A[2]===0?2:1,db=[0,A[2]/g,-A[1]/g].map(x=>x*Math.sign(A[didx===1?2:1])*(didx===1?1:-1)),h=db[didx];
if(h<=0)throw Error('orientation');
for(const [u,v] of W){
 const l=n*u[didx]-b[didx]*u[0],r=n*v[didx]-b[didx]*v[0];
 const cl=B.every(b=>dot(b,u)>0),ch=B.every(b=>dot(b,v)>0);
 const lo=cl?Math.ceil(l/(h*u[0])):Math.floor(l/(h*u[0]))+1,hi=ch?Math.floor(r/(h*v[0])):Math.ceil(r/(h*v[0]))-1;
 if(hi<lo)continue;
 for(let t=0;t<15;t++)if(good(P,n,b[1]+t*db[1],b[2]+t*db[2]))sum+=Math.floor((hi-t)/15)-Math.floor((lo-1-t)/15);
}}
for(const [x,w] of Q.events)if(n%x[0]===0&&good(P,n,n/x[0]*x[1],n/x[0]*x[2]))sum+=w;
return raw(e,n)-sum;
}
function brute(e,n){
const P=forms(e)[0];let total=0;
for(let r=1;r<n;r++)for(let q=r+1;q<=n+r;q++){
 if(e===1?q>=n:(2*r>=n||2*(q-r)>=n))continue;
 if(!good(P,n,q,r))continue;const y=P.map(a=>dot(a,[n,q,r]));let bad=false;
 for(let i=0;i<6;i++){const z=y.filter((a,j)=>i!==j);let row=z.slice(1).map((v,j)=>v-z[j]),S=row.slice();while(row.length>1){row=row.slice(1).map((v,j)=>Math.abs(v-row[j]));S.push(...row);}
 if(S.some(v=>v<=0)||new Set(S).size!==10){bad=true;break;}
 }if(!bad)total++;
}
return total;
}
function av(e,Q){
 const P=forms(e)[0];let total=frac(0);
 for(const [A,W] of Q.lines){
 const [g,c,d]=bez(A[1],A[2]),didx=A[2]===0?2:1,db=[0,A[2]/g,-A[1]/g],h=Math.abs(db[didx]);
 let residues=0;
 for(let n=0;n<15*g;n++){const rhs=-A[0]*n;if(rhs%g)continue;for(let t=0;t<15;t++)if(good(P,n,c*(rhs/g)+t*db[1],d*(rhs/g)+t*db[2]))residues++;}
 for(const [u,v] of W)total=plus(total, frac(residues*(v[didx]*u[0]-u[didx]*v[0]),225*g*h*u[0]*v[0]));
 }
 return total;
}

const Q=[merge(build(1)),merge(build(-1))];
const totals=Q.map(o=>[o.lines.length,o.lines.reduce((a,s)=>a+s[1].length,0),o.events.length]);
if(JSON.stringify(totals)!==JSON.stringify([[90,92,599],[61,61,362]]))throw Error('strata');
for(let n=1;n<=115;n++)for(const q of Q)if(structural(q.e,n,q)!==brute(q.e,n))throw Error([q.e,n]);
const bad=Q.map(q=>av(q.e,q));
let rawNum=0;
for(let n=1;n<=30;n++)rawNum+=100*(raw(1,n+30)+raw(-1,n+30)-raw(1,n)-raw(-1,n))-(20+(n%5===0?1:0))*((n+30)**2-n*n);
const rawSlope=frac(rawNum,90000);
const actual=plus(rawSlope,times(plus(...bad),frac(-1)));
if(actual.toString()!=='-23700563,3780000')throw Error(actual);
console.log(totals,bad.map(x=>x.map(String)),rawSlope.map(String),actual.map(String));

```
