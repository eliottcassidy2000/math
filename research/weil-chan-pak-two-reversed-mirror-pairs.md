# Two reversed mirror pairs reach the missing 7 mod 8 lane without changing the fold

Keep the [middle-vertex lift](https://github.com/eliottcassidy2000/math/blob/75a1138d35213dd31a4f918455e5429e89238dcd/research/weil-chan-pak-one-reversed-mirror-pair.md), but reverse both twin arcs at distinct marks u and v. The mirror-fixed path set is still exactly the original shore's H paths. The full count now equals

    H² + 2(Ku² − Auv Buv) + 2(Kv² − Avu Bvu) + 6 Luv Lvu.

Ku counts the two-path covers whose second path starts at u. Auv and Buv respectively restrict these covers to v ending the first or second path. Luv counts three-path covers whose second and third paths start at u and v in that order; only the first path may be empty.

## Count by actual return word

Every backward shore transition is a reversed marked arc. The chronological list w of these marks has distinct entries. Cutting at the returns gives k+1 left blocks and k+1 right blocks when w has length k. The first left block may be empty and later blocks start at the successive marks. Reflecting and reading the right blocks backward gives the same type of cover for the reversed word. Independently choose the two covers. The middle vertex has k+1 candidate slots, one at each forward shore crossing (including an exterior empty block).

A candidate crossing is blocked only when its endpoints are the two members of an *unused* marked pair. A used mark appears at the start of a left block and at the end of the preceding right block, so it cannot block a crossing within a block. With no blocked crossing all k+1 middle slots work; with exactly one only that slot works; with two or more none works. This rule applies to any number of reversed pairs.

For zero returns, the middle vertex is between two independent shore paths, as before. For the one-letter word (u), the only possible block is at v. Before the return its count is Auv·Buv: the first left block ends at v while the reflected second left block ends at v. After the return the count is the same by reflection, and both events cannot occur in the same two covers. Hence the contribution is 2Ku²−2Auv·Buv. For the words (u,v) and (v,u) there is no unused mark so each pair of covers has three slots. This proves the formula. A full lift is strong iff at least one mark is in the initial strong component of the shore, because the only entries into the first shore from outside it are the marked returns.

## Prime at minimum order within this grammar

The shore rows [16,1,3,7,14], with marks 1 and 3, have nine paths. The full contribution by zero returns, the first mark alone, the second alone, and both returns is 81 + 196 + 1138 + 1176 = **2591**, prime and 7 mod 8. The eleven-vertex lift still has exactly nine mirror-fixed paths. The exhaustive labelled replay rules out a prime 7 mod 8 for shores of order at most four; 2591 is the least such prime within order five. No all-order minimum or coverage claim is made. This is a same-fold two-switch alternative to changing the [size of the middle block](https://github.com/eliottcassidy2000/math/blob/2608c0c1e31326599c72d1e5794f23649c3ed454/research/chan-pak-strong-mirror-lifts-all-odd-residues.md).

## Replay

```js

function graph(n,mask){const a=Array.from({length:n},()=>Array(n).fill(false));let k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){a[i][j]=!!(mask>>k++&1);a[j][i]=!a[i][j]}return a}
function h(a){const n=a.length,N=1<<n,d=new Int32Array(N*n);for(let j=0;j<n;j++)d[(1<<j)*n+j]=1;for(let s=1;s<N;s++)for(let i=0;i<n;i++)if(d[s*n+i])for(let j=0;j<n;j++)if(!(s>>j&1)&&a[i][j])d[(s|1<<j)*n+j]+=d[s*n+i];return d.slice((N-1)*n).reduce((x,y)=>x+y)}
function P(a){const n=a.length,out=[];function rec(l,m){if(l.length===n){out.push(l);return}for(let i=0;i<n;i++)if(!(m>>i&1))rec([...l,i],m|1<<i)}rec([],0);return out}
function reachable(a,u){const s=new Set([u]);for(const i of s)for(let j=0;j<a.length;j++)if(a[i][j])s.add(j);return s.size}
function double(a,u){const n=a.length;return Array.from({length:2*n+1},(_,i)=>Array.from({length:2*n+1},(_,j)=>i===j?false:i<n&&j<n?a[i][j]:i>n&&j>n?a[j-n-1][i-n-1]:i===u&&j===u+n+1?false:i===u+n+1&&j===u?true:i<j))}
function valid(a,l){return l.every((x,k)=>!k||a[l[k-1]][x])}

function multi(a,U){const n=a.length,d=double(a,-1);for(const u of U){d[u][u+n+1]=false;d[u+n+1][u]=true}return d}
function tallyTwo(a,u,v,ps){
 let H=0,Ku=0,Kv=0,Luv=0,Lvu=0,Auv=0,Buv=0,Avu=0,Bvu=0;
 for(const p of ps){
  if(valid(a,p))H++;
  const i=p.indexOf(u),j=p.indexOf(v);
  if(valid(a,p.slice(0,i))&&valid(a,p.slice(i))){Ku++;if(j===i-1)Auv++;if(j===p.length-1)Buv++}
  if(valid(a,p.slice(0,j))&&valid(a,p.slice(j))){Kv++;if(i===j-1)Avu++;if(i===p.length-1)Bvu++}
  if(i<j&&valid(a,p.slice(0,i))&&valid(a,p.slice(i,j))&&valid(a,p.slice(j)))Luv++;
  if(j<i&&valid(a,p.slice(0,j))&&valid(a,p.slice(j,i))&&valid(a,p.slice(i)))Lvu++;
 }
 return [H,2*(Ku**2-Auv*Buv),2*(Kv**2-Avu*Bvu),6*Luv*Lvu];
}
function prime(p){if(p<2)return false;for(let q=2;q*q<=p;q++)if(p%q===0)return false;return true}
const low=Array(6).fill(Infinity);let checks=0,w=[];
for(let n=2;n<=5;n++){
 const ps=P(graph(n,0));
 for(let mask=0;mask<2**(n*(n-1)/2);mask++){
  const a=graph(n,mask);
  for(let u=0;u<n;u++)for(let v=u+1;v<n;v++){
   const [H,A,B,C]=tallyTwo(a,u,v,ps), f=H*H+A+B+C;
   if(n<=4){if(f!==h(multi(a,[u,v])))throw Error("full replay");checks++}
   if(reachable(a,u)!==n&&reachable(a,v)!==n)continue;
   if(f%8===7&&prime(f)){
    if(f<low[n]){low[n]=f;if(n===5)w=[]}
    if(n===5&&f===low[n])w.push({mask,u,v,H,A,B,C,rows:a.map(l=>l.reduce((z,b,j)=>z+(b?1<<j:0),0))});
   }
  }
 }
}
if(String(low)!=="Infinity,Infinity,Infinity,Infinity,Infinity,2591"||checks!==410)throw Error("census "+checks);
if(w.some(x=>h(multi(graph(5,x.mask),[x.u,x.v]))!==2591))throw Error("witness replay");

```
