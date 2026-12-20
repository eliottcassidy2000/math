# Exact two-name panel optima on all smaller boards

This closes sizes 3 through 11 of [Littlewood's fixed-depth two-name problem](https://github.com/eliottcassidy2000/abstract-structures/blob/b671baa4489e5b704126aa21bd47a100ca1ab70f/abstract-concepts/gilbreath-two-name-panel-exact-twelve-thirteen-fourteen.md). Together with the earlier formulas this gives the optimum at **every feasible size n≥3**, uniformly in the deletion probability 0<p<1. It concerns the deterministic inverse norm of synthetic panels, not a statement on prime runs.

Let H=n²−(1+2p)n+2p+p². Here are the optimal norms multiplied by p²:

| n | Scaled optimum |
|---:|:---|
| 3 | 4p−p² |
| 4 | 6−2p |
| 5–7 | H−6 |
| 8–9 | H−6+2p |
| 10–11 | H−4 |

All the small witnesses have an unread triangle. At 5–9 put direct leaves on the two nonroot corners in respective counts (1,1), (2,1), (2,2), (3,2), (3,3). At 10–11 put two leaves on each nonroot corner and one child at the root, carrying two or three leaves. At four put the direct leaf on a nonroot corner.

## Uniform certificates rather than sampling probabilities

The inverse coefficients are the [unsigned incidence formulas](https://github.com/eliottcassidy2000/abstract-structures/blob/6e33f1c3aab3def802728f3a39d2fca32d2273ff/abstract-concepts/gilbreath-two-name-panel-optimal-quadratic-conditioning.md). A read pair incident to the missing singleton has scaled norm 2n−2−2p, since the measured singleton at the other end cancels; other read pairs cost 4. At n=3 all pairs are unread, so the read-pair baseline must not be imposed: the opposite triangle edge has norm 4p−p² and is the largest.

Every invertible unread graph consists of odd unicyclic components. Generate all rooted trees by unordered child multisets, decorate odd cycles by these rooted trees modulo the dihedral action, then take unordered component multisets. Test every root. Counts of unrooted graphs for sizes 3–11 are 1,1,4,9,24,60,168,445,1231.

For each graph and root, the lower certificate is a single signed sum of one inverse row's coefficients that dominates the claimed optimum on the **entire interval [0,1]**, or a measured edge that does so. To find the signs, try evaluating the coefficient signs at five dyadic parameters; these parameters only propose a certificate. The actual test checks the resulting quadratic exactly: test both endpoints and the interior vertex if it is a minimum. For the winning graphs, enumerate every choice of signs on every row, and verify that no signed sum exceeds the claimed optimum anywhere on [0,1]. All coefficients are half-integers and the short replay uses only exact binary-valued arithmetic for its certificate tests. This is a computer-assisted proof, not a probability grid argument.

Three connections behind the proof: the Moore-degree-two cycle organizing each component, the Ferrers-style recursive multiset generation of its rooted decorations, and the signed Gram/overlap perspective that converts a tentative numerical row into an exact polynomial certificate.

```js

const N=11,trees=Array.from({length:N+1},()=>[]),base=[];
for(let n=1;n<=N;n++){
 function go(left,i,s){if(!left){trees[n].push("("+s+")");return;}
  for(let j=i;j<base.length;j++){const [k,a]=base[j];if(k>left)break;go(left-k,j,s+a);}
 }
 go(n-1,0,"");for(const s of trees[n])base.push([n,s]);
}
function parts(s){let d=0,start=1,a=[];for(let i=1;i<s.length-1;i++){if(s[i]==="(")d++;else if(--d===0){a.push(s.slice(start,i+1));start=i+1;}}return a;}
const conn=Array.from({length:N+1},()=>[]);
for(let n=3;n<=N;n++)for(let l=3;l<=n;l+=2){
 function gen(left,S){if(S.length===l){if(left)return;const w=S.join("|"),r=[...S].reverse();for(const t of [S,r])for(let j=0;j<l;j++){const s=t.slice(j).concat(t.slice(0,j)).join("|");if(s<w)return;}const E=Array.from({length:l},(_,i)=>i==l-1?[0,i]:[i,i+1]);let k=l;function add(s,i){for(const t of parts(s)){const j=k++;E.push([i,j]);add(t,j);}}S.forEach(add);conn[n].push(E);return;}
  for(let k=1;k<=left-l+S.length+1;k++)for(const t of trees[k])gen(left-k,[...S,t]);
 }
 gen(n,[]);
}
function make(n){const out=[];function go(left,off,low,j0,E){if(!left){out.push(E);return;}
 for(let k=low;k<=left;k++)for(let j=k===low?j0:0;j<conn[k].length;j++)go(left-k,off+k,k,j,E.concat(conn[k][j].map(e=>e.map(i=>i+off))));
}go(n,0,3,0,[]);return out;}
function rows(n,E,r){
 const A=Array.from({length:n},()=>[]);E.forEach(([i,j],e)=>{A[i].push([j,e]);A[j].push([i,e]);});
 return E.map(([u,v],e)=>{
   let alpha=Array(n).fill(0);
   function dfs(i,a){alpha[i]=a;for(const [j,f] of A[i])if(f!==e&&!alpha[j])dfs(j,-a);}
   dfs(u,1);
   if(alpha[v])alpha=alpha.map(x=>x/2);
   else if(A.reduce((z,a,i)=>z+(alpha[i]?a.filter(([j])=>alpha[j]).length-2:0),0)===0){alpha.fill(0);dfs(v,1);}
   const T=alpha.reduce((a,b)=>a+b,0),q=alpha[r],g=(n-2)*q+T-+(r===u||r===v),f=[1-(n-1)*T+n*g,T-n*q-2*g,2*q],l=[];
   let c=-1;
   for(let i=0;i<n;i++){if(i!==r)l.push([(n-2)*alpha[i]+T-+(i===u||i===v)-g,q-alpha[i]]);for(let j=0;j<i;j++)c+=Math.abs(alpha[i]+alpha[j]);}
   return {f,l,c};
 });
}
const val=({f,l,c},p)=>Math.abs(f[0]+p*(f[1]+p*f[2]))+l.reduce((s,[a,b])=>s+Math.abs(a+b*p),c);

const targets=[[],[],[],[0,4,-1],[6,-2,0],...[5,6,7,8,9,10,11].map(n=>[n*n-n-(n<=9?6:4),(n===8||n===9?4:2)-2*n,1])];
function nonneg(A){const [c,b,a]=A;return c>=0&&c+b+a>=0&&(a<=0||b>=0||b<=-2*a||4*a*c>=b*b);}
function sg(r,p){let {f,l,c}=r;const s=f[0]+p*(f[1]+p*f[2])<0?-1:1;let g=[c+s*f[0],s*f[1],s*f[2]];for(const [a,b] of l){const s=a+b*p<0?-1:1;g[0]+=s*a;g[1]+=s*b;}return g;}
function measured(n,E,r){
 const used=new Set(E.map(([a,b])=>n*Math.min(a,b)+Math.max(a,b))), out=[];
 for(let j=0;j<n;j++)for(let i=0;i<j;i++)if(!used.has(n*i+j))out.push(i===r||j===r?[2*n-2,-2,0]:[4,0,0]);
 return out;
}
const cert=[];
for(let n=3;n<=11;n++){
 const H=targets[n],G=make(n),miss=[];
 for(let i=0;i<G.length;i++)for(let r=0;r<n;r++)if(!measured(n,G[i],r).some(row=>nonneg(row.map((a,i)=>a-H[i])))){
  const R=rows(n,G[i],r);
  if(!R.some(row=>[0,.25,.5,.75,1].some(p=>nonneg(sg(row,p).map((a,i)=>a-H[i])))))miss.push({i,r,E:G[i]});
 }
 cert.push({n,miss:miss.length,first:miss[0]});
}

const winners=[{"n":3,"E":[[0,1],[1,2],[0,2]],"r":0},{"n":4,"E":[[0,1],[1,2],[0,2],[0,3]],"r":1},{"n":5,"E":[[0,1],[1,2],[0,2],[0,3],[1,4]],"r":2},{"n":6,"E":[[0,1],[1,2],[0,2],[0,3],[0,4],[1,5]],"r":2},{"n":7,"E":[[0,1],[1,2],[0,2],[0,3],[0,4],[1,5],[1,6]],"r":2},{"n":8,"E":[[0,1],[1,2],[0,2],[0,3],[0,4],[0,5],[1,6],[1,7]],"r":2},{"n":9,"E":[[0,1],[1,2],[0,2],[0,3],[0,4],[0,5],[1,6],[1,7],[1,8]],"r":2},{"n":10,"E":[[0,1],[1,2],[0,2],[0,3],[3,4],[3,5],[1,6],[1,7],[2,8],[2,9]],"r":0},{"n":11,"E":[[0,1],[1,2],[0,2],[0,3],[3,4],[3,5],[3,6],[1,7],[1,8],[2,9],[2,10]],"r":0}];
for(const {n,E,r} of winners){
 const H=targets[n];
 if(!measured(n,E,r).every(row=>nonneg(H.map((a,i)=>a-row[i]))))throw Error("read pair");
 for(const {f,l,c} of rows(n,E,r))for(const s of [-1,1]){
  function go(i,a,b){if(i===l.length){if(!nonneg([H[0]-a,H[1]-b,H[2]-s*f[2]]))throw Error("upper "+n);return;}
   for(const q of [-1,1])go(i+1,a+q*l[i][0],b+q*l[i][1]);
  }
  go(0,c+s*f[0],s*f[1]);
 }
}
if(cert.some(x=>x.miss))throw Error("lower");
console.log(cert.map(x=>[x.n,make(x.n).length]));

```
