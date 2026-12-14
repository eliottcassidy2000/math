# Exact two-prime length formula for the cap-four, depth-one Gilbreath packet

In the [cap-four two-toll problem](https://github.com/eliottcassidy2000/math/blob/6309b10d3ef441ed075ec4f49b4d355f65c11134/research/ramanujan_gilbreath_depth_one_two_toll_cap_three_prime_seven.md), the divided inside gaps form a word \(a_1,\ldots,a_n\in\{1,2,3,4\}\) with both endpoints 1 and \(|a_{j+1}-a_j|=1\). The two inward boundary driver lists are exactly \((1,1,0,\ldots)\) in divided units. A missing prime wheel tests the normalized prefix positions for avoidance of the zero residue, starting at any allowed translate. The [two-prime bound](https://github.com/eliottcassidy2000/math/blob/a1a3642fc77108a82ce5486174b5c3265ca757fb/research/gilbreath_depth_one_cap_four_two_missing_primes_20261214.md) makes the mod-7 loophole finite for any second odd prime. Here is its exact maximum for **every** second odd prime q≠7, with no growth assumption on q.

Let \(r=q\bmod7\). The exact wheel maximum \(N(q)\) is:
\[
\begin{array}{c|rrrrrr}
r &1&2&3&4&5&6\\ \hline
7N(q)&16q+19&22q+19&36q+25&30q+13&16q+25&20q+13 .
\end{array}
\]
For example \(N(5)=15\), \(N(11)=49\), \(N(13)=39\), \(N(17)=91\). If 7 and q are both missing from the marked modulus, and the actual primes in the run exceed both, this is an unconditional upper bound for the actual packet length. It is exact for the two-prime wheel, not a claim that the optimizing packet is globally admissible for every q or appears on actual primes.

## 1. The five loops modulo seven

Use states \((r,a)\), where the current normalized position is \(r\ne0\bmod7\) and the last gap is \(a\in\{1,2,3,4\}\). A transition uses \(b=a\pm1\) in the range, going to \((r+b,b)\) unless \(r+b\equiv0\). There are five cyclic components: for \(r=1,2,4,5,6\) the two states \((r,3),(r+4\bmod7,4)\) make a two-cycle. All other states are singleton acyclic components. For a small direct certificate, take the following ranks, rows \(r=1,\ldots,6\), columns \(a=1,\ldots,4\):
\[
 \begin{pmatrix}
 0&12&7&13\\14&1&16&2\\3&8&4&9\\
 10&17&13&5\\18&6&2&7\\11&15&9&16
 \end{pmatrix}.
\]
Transitions of equal rank are precisely the five two-cycles; all other transitions increase rank. A loop increases actual normalized position by 7 and length by two. Modulo q at most \(q-2\) complete laps are allowed starting at any particular state of its component, since \(q-1\) laps plus the starting point would see all q residues. Thus \(N(q)\le1+18+5(2(q-2)+1)=10q+4\). In these coordinates a word has steps at most four. It is enough to look at normalized positions from 0 through layer \(\lfloor56q/7\rfloor\): shift the first position into \([0,7q)\) by 7q-periodicity and apply the crude length bound to the remaining span. The scan may allow starts throughout the window without changing the maximum.

## 2. A fixed-size layer matrix and its eventual lines

A layer consists of positions \(7j+r\) with \(r=1,\ldots,6\). Use 24 physical states plus a dummy start and a dummy end. The start can wait across any layer and introduce a first unit gap from a legal predecessor within the layer. The end can record any state whose last gap is 1 and then wait. Each physical gap costs one in a maximum-length computation. Inside a layer, transitions increase r, so a single max-plus transfer matrix \(T_b\) is obtained by ordinary forward substitution from the previous layer. Here b is the additional banned residue in the layer (b=0 means the clean case).

For a clean stretch of \(s\ge64\) layers, each entry of \(T_0^s\) is either impossible or **one affine function of s**, with slope 0 or 2. To prove the assertion, remove repeated loops from any path through the clean slab. If the path starts at a physical input, protect its first edge crossing to the next layer before erasing loops; this preserves the transfer's first-edge condition. The remaining physical path is simple in the five-cycle quotient, using at most one internal edge per two-cycle. Counting the protected edge or first gap, at most 24 physical edges remain and they increase the layer index by at most 24. Adding an available 3+4 loop at a visited cycle costs one layer and adds two gaps. Dummy waits cost one layer and add no gaps, and are available only at a dummy end. Thus each fixed skeleton either has an available loop, has only a dummy wait, or cannot span \(s\ge64\). A loop uses all the extra layers if present (it beats waiting), giving \(2s+c\) with \(c\ge-48\). A wait-only skeleton gives a constant at most 24. Every such skeleton fits for \(s\ge64\), so a loop line dominates any wait-only value whenever available, and the remaining maximum is a single line. This proves the eventual formula across arbitrarily long clean stretches; reading \(s=64,65\) in the exact matrix determines every slope and intercept.

## 3. Symbolic product, not extrapolation over primes

Write \(q=7h+r\). When \(h\ge65\), the struck positions \(jq\) for \(j=0,\ldots,56\) have distinct layers \(jh+\lfloor jr/7\rfloor\), banned residue \(jr\bmod7\), and clean spacings \(h+\lfloor jr/7\rfloor-\lfloor(j-1)r/7\rfloor-1\ge64\). Each clean matrix therefore uses the affine entries just proved. Run the max-plus product storing, for each slope of h, only the largest intercept (same slopes never change order). The finite symbolic product from start to end returns the maximum of the following numbers of lines, with the largest-slope line shown:
\[
\begin{array}{c|rrrrrr}
 r&1&2&3&4&5&6\\ \hline
 \text{line count}&9&12&19&16&9&11\\
 \text{largest slope}&16&22&36&30&16&20\\
 \text{intercept}&5&9&19&19&15&19
\end{array}
\]
All other lines are at most that line at h=65, hence for every \(h\ge65\). Replacing \(h\) by \((q-r)/7\) gives the displayed theorem. For smaller q the replay uses the direct finite automaton on residues modulo \(7q\) (plus current gap), not the layered affine computation. It compares both methods' predictions against direct finite counts for all 166 eligible odd primes up to 1000, covering every prime below the symbolic threshold and checking additional overlapping cases.

This uses the [archived separation of transient and recurrent reads](https://github.com/eliottcassidy2000/abstract-structures/blob/de0820673c4d0f146347c4e63015fafc9503a874/cards/marked-ray-escape/gilbreath-two-height-rib-counter.md): once loops are isolated, the discrete phase controls how a transient inherits a linear cost. It improves the two-prime count only in this specific capped, depth-one packet. It does not turn either input restriction into a property of all prime wall paths.

## Replay

```js
const N=26,S=24,E=25,Z=-(10**12);
const ix=(r,a)=>(r-1)*4+a-1;
function transfer(ban){
 const M=Array.from({length:N},()=>new Float64Array(N).fill(Z));
 M[S][S]=M[E][E]=0;
 for(let r=1;r<=6;r++)if(r!==ban)for(let a=1;a<=4;a++){
  const i=ix(r,a),t=r-a;
  if(a===1&&t>0&&t!==ban)M[i][S]=1;
  if(t===0)continue;
  const v=t>0?t:t+7;
  for(let b of [a-1,a+1])if(b>=1&&b<=4){
   const j=ix(v,b);
   if(t<0)M[i][j]=1;
   else for(let k=0;k<N;k++)if(M[j][k]>Z)M[i][k]=Math.max(M[i][k],M[j][k]+1);
  }
 }
 for(let r=1;r<=6;r++)for(let k=0;k<N;k++)M[E][k]=Math.max(M[E][k],M[ix(r,1)][k]);
 return M;
}
function mul(A,B){
 let R=A.map(_=>new Float64Array(N).fill(Z));
 for(let i=0;i<N;i++)for(let k=0;k<N;k++)if(A[i][k]>Z)for(let j=0;j<N;j++)if(B[k][j]>Z)R[i][j]=Math.max(R[i][j],A[i][k]+B[k][j]);
 return R;
}
const T=[...Array(7).keys()].map(transfer);
let U=T[0];for(let j=1;j<64;j++)U=mul(T[0],U);const V=mul(T[0],U),W=mul(T[0],V);
const L=U.map((row,i)=>[...row].map((u,j)=>{
 let v=V[i][j],w=W[i][j];if(u===Z&&v===Z&&w===Z)return null;
 const a=v-u;if(a!==w-v||(a!==0&&a!==2))throw Error('clean slope '+[i,j,u,v,w]);
 return [a,u-64*a];
}));
function extend(line,dp){
 const next=Array.from({length:N},()=>new Map());
 for(let i=0;i<N;i++)for(let j=0;j<N;j++){const ell=line[i][j];if(!ell)continue;
  for(const [a,b] of dp[j]){const x=a+ell[0],y=b+ell[1];if(y>(next[i].get(x)??Z))next[i].set(x,y);}
 }return next;
}
const cs=T.map(M=>M.map(r=>[...r].map(x=>x===Z?null:[0,x])));
function symbolic(r){
 let dp=Array.from({length:N},()=>new Map());dp[S].set(0,0);
 dp=extend(cs[0],dp); // layer zero
 for(let j=1;j<=56;j++){
  let delta=Math.floor(j*r/7)-Math.floor((j-1)*r/7)-1;
  dp=extend(L.map(R=>R.map(v=>v?[v[0],v[1]+delta*v[0]]:null)),dp);
  dp=extend(cs[j*r%7],dp);
 }
 let a=Math.max(...dp[E].keys()),b=dp[E].get(a), H=65;
 for(let [x,y] of dp[E])if(x<a)H=Math.max(H,Math.ceil((y-b)/(a-x)));
 return {r,a,b,H,intercept:7*b-a*r,terms:[...dp[E]].length};
}


function wheel(P,C){
 const M=P.reduce((a,b)=>a*b,1), N=C*M;
 const good=x=>P.every(p=>x%p!==0);
 const as=Array.from({length:N},()=>[]),is=as.map(()=>[]),out=new Uint8Array(N),start=[];
 for(let r=0;r<M;r++)if(good(r))for(let a=1;a<=C;a++){
  const i=(a-1)*M+r;
  if(a===1){const x=(r+1)%M;if(good(x))start.push(x);}
  for(let b of [a-1,a+1])if(b>=1&&b<=C&&good((r+b)%M)){
   let j=(b-1)*M+(r+b)%M;as[i].push(j);is[j].push(i);
  }
 }
 const reach=new Uint8Array(N),live=new Uint8Array(N), Q=[];
 for(let i=0;i<M;i++)if(good(i)){live[i]=1;Q.push(i);} 
 for(let k=0;k<Q.length;k++)for(let y of is[Q[k]])if(!live[y]){live[y]=1;Q.push(y);}
 for(let i of start)if(live[i])reach[i]=1;
 const F=[...new Set(start.filter(i=>live[i]))];for(let k=0;k<F.length;k++)for(const j of as[F[k]])if(live[j]&&!reach[j]){reach[j]=1;F.push(j);}
 const indeg=new Uint8Array(N),dp=new Int32Array(N).fill(-1),pr=new Int32Array(N).fill(-1);for(let i of start)dp[i]=1;
 for(let i of F)for(let j of as[i])if(reach[j])indeg[j]++;
 const cnt=new Int32Array(N);for(const i of start)cnt[i]=1;const t=F.filter(i=>!indeg[i]);let n=0,last=-1;
 for(let k=0;k<t.length;k++){
  const i=t[k];if(i<M && dp[i]>n){n=dp[i];last=i;}
  for(let j of as[i])if(reach[j]){if(dp[i]+1>dp[j]){dp[j]=dp[i]+1;pr[j]=i;cnt[j]=cnt[i];}else if(dp[i]+1===dp[j])cnt[j]+=cnt[i];if(--indeg[j]===0)t.push(j);}
 }
 function restore(last){let s=[];for(let i=last;i>=0;i=pr[i])s.push(1+Math.floor(i/M));return s.reverse();}
 if(t.length===F.length)return {finite:true,n,F:F.length,w:restore(last),count:F.filter(i=>i<M&&dp[i]===n).reduce((a,i)=>a+cnt[i],0)};
 const color=new Uint8Array(N),stack=[],place=new Int32Array(N).fill(-1);let cyc=[];
 function dfs(i){if(cyc.length)return;color[i]=1;place[i]=stack.length;stack.push(i);for(let j of as[i])if(reach[j]&&indeg[j]){if(color[j]===0)dfs(j);else if(color[j]===1&&!cyc.length)cyc=stack.slice(place[j]);if(cyc.length)break;}stack.pop();color[i]=2;}
 for(let i of F)if(indeg[i]&&!color[i]&&!cyc.length)dfs(i);
 return {finite:false,F:F.length,cycle:cyc.length,word:cyc.map(x=>1+Math.floor(x/M)),start:cyc[0]%M};
}


const formula=[null,[16,19],[22,19],[36,25],[30,13],[16,25],[20,13]];
for(let r=1;r<=6;r++){
 const o=symbolic(r),[a,b]=formula[r];if(o.a!==a||o.intercept!==b||o.H!==65)throw Error('symbolic formula');
 console.log(o);
}
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
let num=0;
for(let q=3;q<=1000;q++)if(q!==7&&prime(q)){
 const z=wheel([7,q],4),[a,b]=formula[q%7];
 if(!z.finite||z.n!==(a*q+b)/7)throw Error('finite replay '+q);num++;
}
if(num!==166)throw Error('missing test prime');
console.log({testedPrimes:num});

```
