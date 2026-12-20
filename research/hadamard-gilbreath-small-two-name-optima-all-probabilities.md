# All small two-name optimum shapes for all deletion probabilities

For the fixed-depth synthetic panel model, the following classification extends the [exact minima](https://github.com/eliottcassidy2000/math/blob/70b1ebc35a70c590d225eb7c836bbbc6d6e2ad97/research/gauss-gilbreath-two-name-panels-exact-three-through-eleven.md) and the [half-deletion equality census](https://github.com/eliottcassidy2000/math/blob/83ba4a02d05cbab5725beb36d52e991dda41e3a7/research/euler-gilbreath-two-name-exact-half-six-through-eleven.md).

Every optimum for 3<=n<=11 is a single triangle with pendant trees, rooted on the triangle. Write (a,b;c) where a,b are counts of direct leaves at the other two triangle vertices, and c is the number of leaves on the root's one child; a dash means that child is absent.

| n | All equality shapes |
|---|---|
|3|(0,0;–)|
|4|(1,0;–)|
|5|(1,1;–)|
|6|(2,1;–)|
|7|(2,2;–)|
|8|(3,2;–)|
|9|(3,3;–)|
|10|(2,2;2), (2,1;3)|
|11|(2,2;3), and (2,1;4) **iff p≤5−√19**|

No optimum appears only at an isolated p. The n=11 conditional optimum has scaled excess exactly max(0,−6+10p−p²). The relevant read is the opposite triangle edge (the edge between the two nonroot triangle vertices). It gives the polynomial excess; a second row gives zero. All other signed rows lie below one of these two as certified below.

## Exact audit

For invertible panels an unread graph is a disjoint union of odd unicycles, by the unsigned incidence criterion. Generate each by attaching unlabeled rooted trees around odd cycles, deduplicating by the dihedral action and by sorting the components. Mark each possible root up to graph isomorphism. The [inverse row construction](https://github.com/eliottcassidy2000/math/blob/2c43cd50128df527bc521488f0149a59bce2e1e6/research/hadamard-gilbreath-two-name-all-optimal-unread-graphs.md) uses alternating signs on a detached tree for a bridge and half-alternating signs on a cut odd cycle. The scaled norm is the largest sum of absolute row coefficients (with the measured-pair baseline included where applicable).

Subtract the known optimum and double every coefficient. The replay uses integer quadratic Bernstein certificates on [0,1]. For each excluded graph one fixed signed row is positive throughout (0,1): its three Bernstein coefficients are nonnegative, with at least one positive. **No subdivision is used.** For each asserted winner, enumerate the signed expansions of every row (their max gives the absolute row sum). Each expansion is bounded above by zero excess or by the stated conditional polynomial, as certified by the opposite Bernstein test. For the conditional winner a signed row attains that polynomial throughout the interval where it is positive, since its absolute sum dominates that signed row everywhere. Counts of checked rooted shapes are 1,3,11,35,113,352,1097,3373,10342. This says nothing about actual prime runs.

```js
console.log((()=>{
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
function rt([a,b,c]){if(!c)return b?[-a/b]:[];let d=b*b-4*a*c;return d<0?[]:[(-b-Math.sqrt(d))/(2*c),(-b+Math.sqrt(d))/(2*c)];}

const expected={"3":["()|()|[]"],"4":["(())|()|[]"],"5":["(())|(())|[]"],"6":["(()())|(())|[]"],"7":["(()())|(()())|[]"],"8":["(()()())|(()())|[]"],"9":["(()()())|(()()())|[]"],"10":["(()())|(()())|[(()())]","(()())|(())|[(()()())]"],"11":["(()())|(()())|[(()()())]","(()())|(())|[(()()()())]"]};
let out={};let maxdepth=0;
function bern([a,b,c],l,h,d){return [a*d*d+b*l*d+c*l*l, a*d*d+b*(l+h)*d/2+c*l*h, a*d*d+b*h*d+c*h*h];}
function plus(F,z,s){return F.map((x,i)=>x+s*z[i]);}
for(let n=3;n<=11;n++){let flat=comps.flatMap((v,i)=>v.map(k=>[i,k])), seen=new Set(),tried=0;
let f=(n===3?[0,4,-1]:n===4?[6,-2,0]:[n*n-n-(n<=9?6:4),2-2*n+(n===8||n===9?2:0),1]).map(x=>2*x);
function g(j,l,part){if(!l){let C=decode(part);for(let r=0;r<n;r++){
function canonical(){let full=[],ix=0;for(let co of part){let R=[];for(let t of co.split("|")){let st=[];for(let c of t)if(c==="("){let a={mark:ix++===r,child:[]};if(st.length)st.at(-1).child.push(a);else R.push(a);st.push(a);}else st.pop();}function fmt(a){return (a.mark?"[":"(")+a.child.map(fmt).sort().join("")+(a.mark?"]":")");}let a=R.map(fmt),b=[...a].reverse();let z=[];for(let j=0;j<a.length;j++)for(let v of [a,b])z.push([...v.slice(j),...v.slice(0,j)].join("|"));full.push(z.sort()[0]);}return full.sort().join(";");}

let key=canonical();if(seen.has(key))continue;seen.add(key);tried++;
let ps=polys(C,r).map(({rows,k})=>({rows:rows.map(z=>z.map(x=>2*x)),k:2*k}));
if(expected[n].includes(key)){
let F=n===11&&key.includes("(()()()())")?[ -12,20,-2]:null;
function check(rows,b,i){if(i===rows.length){if(bern(b,0,1,1).every(x=>x<=0))return;if(F&&bern(plus(b,F,-1),0,1,1).every(x=>x<=0))return;throw Error("upper "+n+" "+key+" "+b);}for(let t of [-1,1])check(rows,plus(b,rows[i],t),i+1);}
for(let {rows,k} of ps)check(rows,[k-f[0],-f[1],-f[2]],0);
if(F&&!ps.some(({rows,k})=>{let b=[k-f[0],-f[1],-f[2]];for(let z of rows)b=plus(b,z,ev(z,.5)<0?-1:1);return String(b)===String(F);}))throw Error("missing lower witness");
}else{
function reject(a,b,d,depth){maxdepth=Math.max(depth,maxdepth);if(depth>12)throw Error("unresolved "+n+" "+key+" "+a+" "+b+" "+d);
let m=(a+b)/(2*d);
for(let {rows,k} of ps){let h=[k-f[0],-f[1],-f[2]];for(let z of rows)h=plus(h,z,ev(z,m)<0?-1:1);let B=bern(h,a,b,d);if(B.every(x=>x>=0)&&B.some(x=>x>0)&&(!a||B[0]>0)&&(b===d||B[2]>0))return;}
reject(2*a,a+b,2*d,depth+1);reject(a+b,2*b,2*d,depth+1);}
reject(0,1,1,0);}
}
return;}for(let i=j;i<flat.length;i++)if(flat[i][0]<=l)g(i,l-flat[i][0],[...part,flat[i][1]]);}
g(0,n,[]);if(expected[n].some(x=>!seen.has(x)))throw Error(n);out[n]=tried;}return {out,maxdepth};
})());
```
