# Three adjacent square sums suffice in a large verified range for graceful trees

Read [Fermat’s palette and overlap card](https://github.com/eliottcassidy2000/abstract-structures/blob/2651c4605bc281fb492afb91742b665254ae92aa/abstract-concepts/overlap-transfer-and-square-palette-deficit.md) first. On literal labels 1 through n its palette bound is n−ceil(sqrt(n+1)) square-sum edges in a graceful tree. Its nearest two squares attain the entire palette as a forest, but that particular forest may fail to extend. We separate the number of sums a tree needs from the choice of a particular forest.

## Finite result and first necessary third sum

At n=5 and every 7≤n≤3200, explicit graceful trees achieve the palette bound using only the three eligible squares nearest n+1 (ties favor the smaller square). A graceful tree here has exactly one edge of each difference from 1 to n−1. This is a finite existence result for some tree on the stated labels, not the Graceful Tree Conjecture and not an all-order three-sum theorem.

At n=6, attaining the palette bound of three would require the edges 1–3 and 3–6 as the only square-sum choices for differences 2 and 3, along with the compulsory edge 1–6 of difference 5. They form a triangle. Fermat's tree {1–6,1–5,2–5,1–3,4–5} gives the maximum of two.

At n=19, the only square-sum realizations of differences 13 and 14 are 6–19 and 1–15. They force sums 25 and 16, respectively. If these are the only two sums allowed, differences 4 and 5 require 6–10 and 10–15. The compulsory 1–19 then closes the five-cycle 1–15–10–6–19–1. The third square 9 lets 2–7 replace 10–15. In increasing difference order, a complete witness is:
```
12–13, 7–9, 11–14, 6–10, 2–7, 5–11, 9–16, 4–12, 8–17,
3–13, 7–18, 2–14, 6–19, 1–15, 3–18, 1–17, 1–18, 1–19.
```
The first 14 edges are square-sum, using 9,16,25. The finite replay also finds a two-sum saturation witness at every earlier order at which saturation was possible (between 5 and 18, excluding 6).

## Infinitely many orders where any saturator needs at least three squares

Take an integer a≥4, let S=a², U=(a+1)², g=2a+1 and C=S+t, where
```
t = (a+4)/2    when a is even,
t = (3a+5)/2   when a is odd.
```
Then S<C<U, C≡2 mod g, and t≠1. Indeed 4S≡1 mod g and 4t≡7 mod g. Put n=C−1.

The candidate sums for a difference d on 1 through n are the integers with parity d in [d+2,2n−d], centered at C. The closest eligible square to C of each parity is unique here: they are S and U. The midpoint of the neighboring competitors of the parity of U is S+1 and of the parity of S is U+1. For either of S,U, the greatest available difference of its parity is d=C−2−|s−C|. The candidate interval for that difference reaches only out to distance |s−C|, so uniqueness forces the sum s. A palette-saturating tree must use both these differences and hence both these sums.

If only those two squares are used, each square-capable difference has just one eligible edge, because sum and difference fix both endpoints and S and U have opposite parity. Thus every such tree must keep the *entire* two-square forest. Its edges preserve the residue orbit of x under x↦S−x mod g. Every orbit occurs, since n≥g. There are a+1 residue orbits, and the palette edge count makes exactly a+1 forest components, so the components are precisely those orbits. Since n≡1 mod g, 1 and n already lie in one component. Their compulsory longest edge has sum C, which is not a square, and would create a cycle. Therefore **any** saturator at these infinitely many orders uses at least three square values. The statement does not assert saturation at orders outside the replay.

## Verification method

Retain only edges of the allowed squares for a square-capable difference and retain all edges for the other differences. The test looks for a rainbow spanning tree. Alternating exchanges either extend a rainbow forest or give a color set whose union has insufficient graphic rank, the usual rainbow-tree criterion (see [Suzuki’s paper](https://arxiv.org/abs/1102.4802)). Each output tree is independently checked for endpoints, edge differences, permitted square values, acyclicity, and square-edge total. The two failure certificates above do not rely on the search.

The run checks 3,195 positive witnesses with a total of 4,999,256 square-sum edges across those trees. The only failure of saturation in the range is n=6.

```js

function setup(n,keep=1e9){
 const all=Array.from({length:n},()=>[]), sq=all.map(()=>[]);
 const sums=[];
 for(let r=2;r*r<=2*n-1;r++) sums.push(r*r);
 sums.sort((a,b)=>Math.abs(a-(n+1))-Math.abs(b-(n+1))||a-b);
 for(const s of sums.slice(0,keep)) for(let u=Math.max(1,s-n);2*u<s;u++)sq[s-2*u].push([u,s-u]);
 for(let d=1;d<n;d++)if(!sq[d].length)for(let u=1;u+d<=n;u++)all[d].push([u,u+d]);
 return [all,sq];
}
function cert(n,F,sq){
 const p=Array.from({length:n+1},(_,i)=>i),r=i=>p[i]===i?i:(p[i]=r(p[i]));let cnt=0;
 for(let d=1;d<n;d++){
   if(!F[d])return -1;
   const [u,v]=F[d];
   const a=r(u),b=r(v);
   if(!(u>=1&&v<=n&&v-u===d&&a!==b))throw Error("bad tree "+n);
   const is=Number.isInteger(Math.sqrt(u+v));if(sq[d].length&&(!is||!sq[d].some(([i,j])=>i===u&&j===v)))throw Error("bad color "+n);
   p[a]=b; cnt+=is;
 }
 return cnt;
}
function solve(n,all,sq,free=0,warm=null){
 const A=sq.map((L,d)=>L.length&&d!==free?L:all[d]), F=warm?warm.slice():Array(n);
 if(!warm){
  const p=Array.from({length:n+1},(_,i)=>i),r=i=>p[i]===i?i:(p[i]=r(p[i]));
  for(let d=n-1;d>0;d--)for(const e of A[d]){
    const [a,b]=e.map(r);if(a!==b){p[a]=b;F[d]=e;break;}
  }
 }
 while(true){
  const adj=Array.from({length:n+1},()=>[]), seen=Array(n),Q=[];
  for(let d=1;d<n;d++)if(F[d]){
   const [u,v]=F[d];adj[u].push([v,d]);adj[v].push([u,d]);
  }else{seen[d]=null;Q.push(d);}
  if(!Q.length)return [F,[]];
  const R=new Int32Array(n+1), P=R.slice(), D=R.slice(), E=R.slice();
  for(let i=1;i<=n;i++)if(!R[i]){
   R[i]=i;const stack=[i];
   while(stack.length){const u=stack.pop();for(const [v,d] of adj[u])if(!R[v]){
    R[v]=i;P[v]=u;D[v]=D[u]+1;E[v]=d;stack.push(v);
   }}
  }
  let aug=null;
  find:for(let j=0;j<Q.length;j++){
   const d=Q[j];for(const e of A[d]){
    if(e===F[d])continue;let [u,v]=e;
    if(R[u]!==R[v]){aug=[d,e];break find;}
    while(u!==v){
     if(D[u]<D[v])[u,v]=[v,u];
     const c=E[u];
     if(seen[c]===undefined){seen[c]=[d,e];Q.push(c);}
     u=P[u];
    }
   }
  }
  if(!aug)return [F,Q.sort((a,b)=>a-b)];
  while(aug){const [d,e]=aug;F[d]=e;aug=seen[d];}
 }
}

const LIMIT=3200;
let winners=0, squareEdges=0;
const failures=[];
for(let n=5;n<=LIMIT;n++){
  const [all,sq]=setup(n,3), [F,C]=solve(n,all,sq);
  const upper=n-Math.ceil(Math.sqrt(n+1));
  if(sq.filter(L=>L.length).length!==upper)throw Error("palette size "+n);
  if(C.length)failures.push([n,C]);
  else{
    const count=cert(n,F,sq);
    if(count!==upper)throw Error("bad count "+n);
    winners++;squareEdges+=count;
  }
}
if(JSON.stringify(failures)!=="[[6,[2,3,5]]]"||winners!==LIMIT-5||
   squareEdges!==4999256)throw Error("finite census");
for(let n=5;n<=19;n++)if(n!==6){
  const [all,sq]=setup(n,2),[F,C]=solve(n,all,sq);
  if(n===19){
    if(C.join()!=="4,5,13,14,18")throw Error("lost forced cycle");
  }else if(C.length||cert(n,F,sq)!==n-Math.ceil(Math.sqrt(n+1)))
    throw Error("earlier two-sum obstruction");
}
console.log({limit:LIMIT,winners,squareEdges,failures});
```
