# The best replacement 11-name panel changes from connected to disconnected

In the [fixed-depth two-name panel](https://github.com/eliottcassidy2000/math/blob/3020f5e81c492424c7a58fb33e76aee261ae3b84/research/hadamard-gilbreath-small-two-name-optima-all-probabilities.md), forbid the rooted unread graph that wins for every deletion probability (0<p<1). The next minimum in the same scaled units is

    106 − 20p + p² + min{max(0, −6+10p−p²), 2}.

Below p*=5−√17 the unique replacement is Hadamard's other graph: a rooted triangle with leaf counts 2 and 1 on the nonroot vertices, and one root child with four leaves. Above p* the unique replacement is **disconnected**: the root lies on a triangle whose other vertices each carry two leaves (seven vertices), and the other component is a triangle with one leaf (four vertices). The two tie at p*. Below 5−√19 the replacement still ties the original optimum. This is a robustness result for the synthetic inverse norm, not for prime gaps.

## Exact certificate

For the disconnected graph, the scaled norm is exactly 108−20p+p². A single signed inverse row gives that polynomial, and the quadratic Bernstein upper check on [0,1] bounds all signed rows by it. Hadamard gives the connected candidate's exact excess max(0,−6+10p−p²). The crossover solves −6+10p−p²=2.

Enumerate the 10,342 rooted invertible unread graphs (disjoint unions of odd unicycles) using the same marked-tree generator and inverse polynomial rows as Hadamard. For each of the 10,339 other graphs, one signed row is strictly above 106−20p+p² on (0,5/8), and one is strictly above 108−20p+p² on [5/8,1). These fixed rational ranges suffice because the connected candidate has zero excess up to 5/8 and the disconnected candidate gives excess 2 thereafter. The signs are chosen at the dyadic midpoints; the certificate is the exact three Bernstein coefficients, not a test grid. Coefficients are integer or half-integer and intermediates are exact dyadic values in the small ranges below.

## Replay

```js
"use strict";
let trees=[[],["()"]];
for(let m=2;m<=11;m++){let T=trees.flatMap((z,i)=>z.map(k=>[i,k])).sort((a,b)=>a[1].localeCompare(b[1]));let out=[];function g(k,left,s){if(!left)out.push("("+s+")");else for(let i=k;i<T.length;i++)if(T[i][0]<=left)g(i,left-T[i][0],s+T[i][1]);}g(0,m-1,"");trees.push(out);}
let comps=[[],[],[]];
for(let n=3;n<=11;n++){let out=new Set();for(let len=3;len<=n;len+=2){function g(a,l){if(a.length===len){if(l)return;let b=[...a].reverse(),k=a.join("|");for(let j=0;j<len;j++)for(let v of [a,b])if([...v.slice(j),...v.slice(0,j)].join("|")<k)return;out.add(k);return;}for(let t=1;t<=l-(len-a.length-1);t++)for(let z of trees[t])g([...a,z],l-t);}g([],n);}comps.push([...out]);}
function decode(parts){let C=[];const v=()=>C.push([])-1;const e=(i,j)=>{C[i].push(j);C[j].push(i)};for(let co of parts){let cy=[];for(let t of co.split("|")){let st=[];for(let c of t)if(c==="("){let x=v();if(st.length)e(st.at(-1),x);else cy.push(x);st.push(x);}else st.pop();}for(let i=0;i<cy.length;i++)e(cy[i],cy[(i+1)%cy.length]);}return C;}
let all=C=>C.flatMap((a,i)=>a.filter(j=>i<j).map(j=>[i,j]));

function polys(C,r){let n=C.length,E=all(C),res=[];
for(let [u,v] of E){let A=Array(n).fill(0),see;function calc(w){A.fill(0);see=new Set();function go(i,a){if(see.has(i))return;see.add(i);A[i]=a;for(let j of C[i])if(!((i===u&&j===v)||(i===v&&j===u)))go(j,-a);}go(w,1);}calc(u);
if(see.has(v))A=A.map(a=>a/2);else if([...see].reduce((s,x)=>s+C[x].filter(j=>see.has(j)).length-2,0)===0)calc(v);
let T=A.reduce((s,x)=>s+x,0),q=A[r],g=(n-2)*q+T-Number(r===u||r===v);
let rows=[[1-(n-1)*T+n*g,T-n*q-2*g,2*q]],k=-1;
for(let i=0;i<n;i++)if(i!==r)rows.push([(n-2)*A[i]+T-Number(i===u||i===v)-g,q-A[i],0]);
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)k+=Math.abs(A[i]+A[j]);
res.push({rows,k});
}
if(E.length<n*(n-1)/2)res.push({rows:[[2*n-2,-2,0]],k:0});
return res;}
function ev([a,b,c],p){return a+b*p+c*p*p;}



const n=11,flat=comps.flatMap((v,i)=>v.map(k=>[i,k])), seen=new Set(),bad=[], bkey="(()())|(())|[(()()()())]",ckey="(()())|(()())|[];(())|()|()",wkey="(()())|(()())|[(()()())]";
function bern([a,b,c],l,h,d){return [a*d*d+b*l*d+c*l*l,a*d*d+b*(l+h)*d/2+c*l*h,a*d*d+b*h*d+c*h*h]}
function diff([a,b,c],[x,y,z]){return [a-x,b-y,c-z]}
function add(a,z,s){return a.map((x,i)=>x+s*z[i])}
function signed({rows,k},p){return rows.reduce((a,z)=>add(a,z,ev(z,p)<0?-1:1),[k,0,0]);}
function proof(row,target,l,h,d){const v=bern(diff(row,target),l,h,d);return v.every(x=>x>=0)&&v.some(x=>x>0);}
function run(j,l,part){if(l){for(let i=j;i<flat.length;i++)if(flat[i][0]<=l)run(i,l-flat[i][0],[...part,flat[i][1]]);return;}
const C=decode(part);for(let r=0;r<n;r++){function canonical(){let full=[],ix=0;for(let co of part){let R=[];for(let t of co.split("|")){let st=[];for(let c of t)if(c==="("){let a={mark:ix++===r,child:[]};if(st.length)st.at(-1).child.push(a);else R.push(a);st.push(a);}else st.pop();}function fmt(a){return (a.mark?"[":"(")+a.child.map(fmt).sort().join("")+(a.mark?"]":")");}let a=R.map(fmt),b=[...a].reverse();let z=[];for(let j=0;j<a.length;j++)for(let v of [a,b])z.push([...v.slice(j),...v.slice(0,j)].join("|"));full.push(z.sort()[0]);}return full.sort().join(";");}
const key=canonical();if(seen.has(key))continue;seen.add(key);const ps=polys(C,r);
if(key===wkey||key===bkey)continue;
if(key===ckey){let top=[108,-20,1];for(const {rows,k} of ps){function rec(i,z){if(i===rows.length){if(bern(diff(z,top),0,1,1).some(x=>x>0))throw Error("C Upper "+z);return;}for(const e of [-1,1])rec(i+1,add(z,rows[i],e));}rec(0,[k,0,0]);}if(!ps.some(z=>String(signed(z,.5))===String(top)))throw Error("C lower");continue;}
let ok1=ps.some(z=>{const row=signed(z,.8125);return proof(row,[108,-20,1],5,8,8)&&bern(diff(row,[108,-20,1]),5,8,8)[0]>0;}),ok0=ps.some(z=>proof(signed(z,.3125),[106,-20,1],0,5,8));if(!ok1||!ok0)bad.push({key,ok1,ok0});
}};
run(0,n,[]);if(seen.size!==10342||bad.length||![wkey,bkey,ckey].every(x=>seen.has(x)))throw Error(JSON.stringify(bad));console.log({rootedShapes:seen.size,excluded:seen.size-3});
```
