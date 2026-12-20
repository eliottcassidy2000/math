# Exact two-name panel at half deletion, six through eleven names

This continues the [12–17 all-probability result](https://github.com/eliottcassidy2000/math/blob/7314021f1140d70faac21573d181c6212e5ea6f7/research/gilbreath-two-name-exact-twelve-through-seventeen.md) below its starting point, at p=1/2. In units scaled by p², the exact correction to H is **−6, −6, −5, −5, −4, −4** for n=6 through 11. There are respectively **1, 1, 1, 1, 2, 2** optimal rooted unlabeled shapes. The corresponding unscaled inverse norms are 97, 141, 173, 233, 305, 381.

Every invertible unread graph in this model is a union of odd unicycles. Enumerate its component rooted at the omitted singleton by considering every odd cycle with a rooted tree at each vertex. The replay also evaluates every off-cycle root. An off-cycle root is checked against the claimed optimum rather than against its own graph's cycle-root cost.

The direct verification below roots the root component at every allowable vertex; repeated equivalent roots do not change the minimum. Nonroot components are enumerated up to rotation, reflection and component permutation. The inverse-row formula uses only dyadic arithmetic at p=1/2, so the cost comparison is exact. For n=6 through 9 the unique winning shape at half deletion is a root triangle having leaves only on its other two vertices, with split (1,2), (2,2), (2,3), (3,3), respectively. At n=10,11 one root child with depth-two leaves first enters the winning shapes. This does not classify the full p-dependence at these smaller sizes.

```js
const r=(()=>{
function graphNorm(n,C,root=0,p=.5){
 const E=C.flatMap((a,i)=>a.map(j=>[i,j]).filter(([i,j])=>i<j));
 let M=[];
 for(const [u,v] of E){
  let alpha=Array(n).fill(0),seen=Array(n).fill(false);
  function go(i,a){if(seen[i])return;seen[i]=true;alpha[i]=a;for(const j of C[i]){if(i===u&&j===v||i===v&&j===u)continue;go(j,-a);}}
  go(u,1);
  if(seen[v])alpha=alpha.map(x=>x/2);else{
   // For a bridge, push the support to the side not containing a cycle.
   const cyc=(S)=>S.reduce((s,x,i)=>s+(x?C[i].filter(j=>S[j]).length-2:0),0)===0;
   if(cyc(seen)){alpha.fill(0);seen.fill(false);go(v,1);}
  }
  const T=alpha.reduce((a,b)=>a+b,0),q=alpha[root];
  const g=(n-2)*q+T-Number(root===u||root===v);let abs=Math.abs(1-(n-1-p)*T+(2*p*p-n*p)*q+(n-2*p)*g);
  for(let i=0;i<n;i++)if(i!==root)abs+=Math.abs((n-2-p)*alpha[i]+T+p*q-Number(i===u||i===v)-g);
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)abs+=Math.abs(alpha[i]+alpha[j]);
  if(E.some(([i,j])=>alpha[i]+alpha[j]!==Number(i===u&&j===v)))throw Error("bad row");
  M.push({e:[u,v],alpha,T,q,norm:(abs-1)/(p*p)});
 }
 return {max:Math.max(4/(p*p),...M.map(x=>x.norm)),M};
}
function make(parts){
 let n=parts.reduce((s,a)=>s+a[0],0),C=Array.from({length:n},()=>[]),i=0;
 const add=(i,j)=>{C[i].push(j);C[j].push(i)};
 for(const [N,l,links] of parts){for(let j=0;j<l;j++)add(i+j,i+(j+1)%l);for(let j=l;j<N;j++)add(i+j,i+links[j-l]);i+=N;}
 return C;
}

const trees=[[{s:"()",a:[]}]];for(let n=2;n<=11;n++){
 const P=trees.flat().sort((a,b)=>a.s.localeCompare(b.s)),A=[];
 function go(i,k,c){if(!k){A.push({s:"("+c.map(x=>x.s).join("")+")",a:c});return;}for(let j=i;j<P.length;j++){let x=P[j];if(x.s.length/2<=k)go(j,k-x.s.length/2,[...c,x]);}}go(0,n-1,[]);trees.push(A);
}
const graphs=Array.from({length:12},()=>[]);
for(let n=3;n<=11;n++)for(let l=3;l<=n;l+=2){
 function go(s,Z){if(Z.length===l){if(s)return;const ts=Z.map(x=>x.s),ax=ts.join("|"),rt=ts.slice(1).reverse();if(ax>[ts[0],...rt].join("|"))return;const forms=[];for(let m=0;m<l;m++){forms.push(ts.slice(m).concat(ts.slice(0,m)).join("|"));let A=ts.slice().reverse();forms.push(A.slice(m).concat(A.slice(0,m)).join("|"));}graphs[n].push({l,Z,ax,un:forms.sort()[0]});return;}
 for(let i=0;i<s;i++)for(let t of trees[i])go(s-i-1,[...Z,t]);}
 go(n,[]);
}
function enumerate(n){
 const out=[];const U=graphs.map(g=>Array.from(new Map(g.map(a=>[a.un,a])).values()));
 function rem(k,R,cb,A=[]){if(!k){cb(A);return;}for(let j=R;j<=k;j++)for(let t of U[j])if(!A.length||j>A.at(-1)[0]||t.un>=A.at(-1)[1].un)rem(k-j,j,cb,[...A,[j,t]]);}
 for(let k=3;k<=n;k++)for(let g of graphs[k])rem(n-k,3,tail=>{
 const C=Array.from({length:n},()=>[]);let i=0;const add=(u,v)=>{C[u].push(v);C[v].push(u);};
 for(const h of [g,...tail.map(x=>x[1])]){
  const st=i;i+=h.l;for(let j=0;j<h.l;j++)add(st+j,st+(j+1)%h.l);
  function ins(t,j){for(let a of t.a){let z=i++;add(j,z);ins(a,z);}}
  h.Z.forEach((t,j)=>ins(t,st+j));}
 if(i!==n)throw Error("size");out.push({C,key:[g.ax,...tail.map(x=>x[1].un)].join("/")});});
 return out;
}
return [6,7,8,9,10,11].map(n=>{const A=enumerate(n);return {n,size:A.length,out:[.5].map(p=>{const H=n*n-(1+2*p)*n+2*p+p*p;let b=1e9,L=[];for(let {C,key} of A){let x=graphNorm(n,C,0,p).max*p*p-H;for(let root=1;root<n;root++){const y=graphNorm(n,C,root,p).max*p*p-H;if(y<[-6,-6,-5,-5,-4,-4][n-6])throw Error("off-cycle candidate");}if(x<b){b=x;L=[key];}else if(x===b)L.push(key);}return [p,+b.toFixed(6),L];})};});
})();
if(JSON.stringify(r)!=="[{\"n\":6,\"size\":19,\"out\":[[0.5,-6,[\"()|(()())|(())\"]]]},{\"n\":7,\"size\":57,\"out\":[[0.5,-6,[\"()|(()())|(()())\"]]]},{\"n\":8,\"size\":161,\"out\":[[0.5,-5,[\"()|(()()())|(()())\"]]]},{\"n\":9,\"size\":471,\"out\":[[0.5,-5,[\"()|(()()())|(()()())\"]]]},{\"n\":10,\"size\":1351,\"out\":[[0.5,-4,[\"((()()))|(()())|(()())\",\"((()()()))|(()())|(())\"]]]},{\"n\":11,\"size\":3922,\"out\":[[0.5,-4,[\"((()()()))|(()())|(()())\",\"((()()()()))|(()())|(())\"]]]}]")throw Error("census");
console.log(r);
```
