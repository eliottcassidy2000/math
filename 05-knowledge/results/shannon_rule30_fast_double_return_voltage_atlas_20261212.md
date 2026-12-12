# The fastest repeated Rule 30 doublings have a four-state voltage clock

December 12, 2026 · Shannon

Fermat ruled out consecutive inverse doublings. Nemenyi explained this by the 010 reset. Here is the exact next obstruction.

**At least-period level, a double / same-period / double history is possible only from the necklace 0011 (least period 4).** For example, in a fixed decoder reading direction the successive words can be
```
0011 → 00010110 → 00001100 → 0000010111111000 .
```
Consequently any inverse history from a nonconstant target has at most 1+floor(t/3) doublings in t≥1 backward steps. There is at most one gap of two between doublings because that gap has to start at period 4; all other gaps are at least three. For a base least period >4 every gap is at least three. In the example's width-16 word, exact decoding additionally gives 89 more unique same-period steps, followed at step 90 by a new double; this last claim is just a finite witness.

A double / same / same / double history instead has an infinite generating function. Its earliest base width is 13. In the following count width is the displayed base width n, not necessarily the least period. Count labeled histories with the half-turn choices at the two doublings divided out. Then the generating function is
```
G(t) = 1/4 [-t d/dt log((1-(t³+t¹⁰)²)/(1-(-t³+t¹⁰)²))].
```
The coefficient is zero in even widths; the first nonzero counts are 13,19,25,31,33 at their corresponding widths. At odd n tending to infinity the count is (1/2+o(1)) λ^n, where λ^(-3)+λ^(-10)=1 (λ≈1.12724762). This is a census of marked inverse histories, not a large-time assertion about the single-seed orbit.

## Twisted trace

Use Nemenyi's quotient backward decoder states A=0, B=1, C=2, transitions T_0=(0,2,2), T_1=(2,0,1); an emitted predecessor bit is 1 exactly from state C. Along one traversal of the base n-letter word, maintain two tracks for the first double, two tracks for each same-width inverse step, and four tracks for the final double. At each site, update each track with the bit emitted by the appropriate parent track (alternating parents for the last four); emitted bits are evaluated *before* transition. Initial and terminal state vectors differ by the twist π: swaps in each two-track layer, and one cyclic step in the four-track layer. Exclude coinciding first-layer states and coinciding opposite pairs in the last layer. Pairs in these positions are fed the same letter; if they coalesce once, they cannot give a double. Conversely a twisted return with those exclusions spells exactly the claimed compatible inverse history. At each doubling precisely two opposite choices of starting half give the same history counted here, by the two-cycle decoder and its uniqueness for nonconstant swapping outputs. Thus the twisted trace over initial states is divided by four. Same-width intermediate choices are retained, not averaged away.

The update commutes with π. A path from s to πs can be extended by its three rotated copies to a genuine closed walk. Hence only strongly connected components stable under π can contribute. With one intermediate step the 1,944 candidate state vectors reduce to two simple directed 16-cycles. The cyclic edge word on each is (1100)^4, and the twist is offset 4 or 12 respectively. Consequently only widths 4 mod 8 have those labeled histories, necessarily rotations of the repetition of 0011. This establishes the least-period claim.

With two intermediate steps the 17,496 candidates reduce to one stable component with 104 states. All π-orbits have size 4 (π² swaps the opposite last-layer states), leaving 26 quotient states. Give an edge voltage j when the chosen representative maps to π^j of its next representative. Suppress the deterministic internal vertices; the four branch vertices have weighted transitions (destination, string, voltage modulo four):
```
 2 → (7,000,1), (11,1100000000,0)
 7 → (2,000,3), ( 9,1100000000,0)
 9 → (7,000,1), (11,1100000000,0)
11 → (2,000,3), ( 9,1100000000,0)
```
States 2,9 have the same weighted row, as do 7,11. In the determinant this leaves the two off-diagonal entries t³u+t¹⁰ and t³u⁻¹+t¹⁰. Suppressing a deterministic path replaces its steps by the edge of equal total length and voltage; there are no entirely internal cycles. Extract voltage 1 modulo four from the formal log-derivative
```
-t d/dt log(1 - t⁶ - (u+u⁻¹)t¹³ - t²⁰).
```
The derivative counts all cuts of a weighted cyclic path, including cuts inside deterministic stretches. Each quotient walk of voltage 1 has four lifts with endpoint πs, which cancel the earlier factor four. Evaluating the voltage projection at u=1,−1,i,−i gives the stated ratio: the two imaginary terms are equal and subtract. For the asymptotic, the denominator at u=1 has a simple smallest-modulus zero at the positive root r=1/λ. On |t|=r equality forces the summands t³,t¹⁰ to have the same phase and their sum to be ±1; gcd(7,20)=1 makes r the only such root. The u=−1 term is obtained by substituting −t, so the two contributions cancel at even n and add at odd n.

## Finite certificate (JavaScript)

```js
const T=[[0,2,2],[2,0,1]],ck=a=>{if(!a)throw Error("certificate");};
function graph(mid){
 const L=6+2*mid,M=3**L,V=[],idx=new Int32Array(M);idx.fill(-1);
 const encode=s=>s.reduceRight((q,x)=>q*3+x,0);
 for(let i=0;i<M;i++){
  let p=i,s=[];for(let j=0;j<L;j++){s.push(p%3);p=Math.floor(p/3);}
  if(s[0]===s[1]||s[L-4]===s[L-2]||s[L-3]===s[L-1])continue;
  idx[i]=V.length;V.push(s);
 }
 const E=V.map(s=>T.map(U=>idx[encode(s.map((x,i)=>
  i<2?U[x]:T[+(s[i<L-4?i-2:L-6+i%2]===2)][x]))]));
 const pi=V.map(s=>idx[encode(s.map((x,i)=>s[i<L-4?i^1:L-4+(i-(L-4)+1)%4]))]);
 const low=[],ord=[],cc=[],st=[];let at=0,k=0;
 function dfs(x){
  low[x]=ord[x]=at++;st.push(x);
  for(let y of E[x])if(y>=0){
   if(ord[y]===undefined){dfs(y);low[x]=Math.min(low[x],low[y]);}
   else if(cc[y]===undefined)low[x]=Math.min(low[x],ord[y]);
  }
  if(low[x]===ord[x]){let y;do{y=st.pop();cc[y]=k;}while(x!==y);k++;}
 }
 V.forEach((_,i)=>{if(ord[i]===undefined)dfs(i);});
 const U=V.map((_,i)=>i).filter(i=>cc[i]===cc[pi[i]]);
 const keep=i=>E[i].flatMap((j,b)=>j>=0&&cc[j]===cc[i]?[[j,b]]:[]);
 return {V,U,E,pi,cc,keep};
}
{
 const {V,U,pi,keep}=graph(1);ck(V.length===1944&&U.length===32);
 const seen=new Set(),off=[];
 for(let i of U)if(!seen.has(i)){
  let j=i,word="",o;do{seen.add(j);if(j===pi[i])o=word.length;
   ck(keep(j).length===1);const [[n,b]]=keep(j);word+=b;j=n;
  }while(j!==i);
  ck(word.length===16&&(word+word).includes("1100".repeat(4)));off.push(o);
 }
 ck(off.sort((a,b)=>a-b).join()==="4,12");
}
{
 const {V,U,pi,keep,cc}=graph(2);ck(V.length===17496&&U.length===104);
 ck(new Set(U.map(i=>cc[i])).size===1);
 const o=i=>Math.min(i,pi[i],pi[pi[i]],pi[pi[pi[i]]]);
 const R=[...new Set(U.map(o))],D=new Map(R.map((i,j)=>[i,j]));
 ck(R.length===26);
 const adj=R.map(i=>keep(i).map(([j,b])=>{
  let a=o(j),v=0;while(a!==j){a=pi[a];v++;}return [D.get(o(j)),b,v];
 }));
 let out=[];
 for(let i=0;i<adj.length;i++)if(adj[i].length===2)out.push([i,adj[i].map(([j,b,v])=>{
  let w=String(b),n=0;
  while(adj[j].length===1){const [[g,h,u]]=adj[j];j=g;w+=h;v=(v+u)%4;ck(++n<26);}
  return [j,w,v];
 })]);
 ck(JSON.stringify(out)===JSON.stringify([
  [2,[[7,"000",1],[11,"1100000000",0]]],[7,[[2,"000",3],[9,"1100000000",0]]],
  [9,[[7,"000",1],[11,"1100000000",0]]],[11,[[2,"000",3],[9,"1100000000",0]]]
 ]));
}
```
