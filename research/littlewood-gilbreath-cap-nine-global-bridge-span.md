# The global cap-nine depth-three span law

Take the depth-three 105-wheel at half-gap cap nine and positive output divisible by three, and add avoidance of multiples of an extra prime p coprime to 105. Write L(p) for the maximum displacement from first to last state, in half-gap coordinates, and N(p) for the maximum appended-cell count. **Both are global**, allowing changes of recurrent component. Put q = p mod 105. Then
```
L(p) = p H(q) + O(1)
N(p) = (6/35) p H(q) + O(1).
```
The error is absolute. The global leading constants improve on the confined constants in exactly 24 of the 48 unit classes. The largest leading constant increases from 57 to 62; the class 32 goes from 36 to 61. These are two-wheel admissibility bounds, not assertions of actual consecutive-prime occurrences at any p.

## The directed bridges

Use the state (u,a,b,c), where u is the terminal residue mod 105 and a,b,c are the last three gaps. Write its compact ID as 1000u+100a+10b+c. Use the [105-wheel proof](https://github.com/eliottcassidy2000/math/blob/4813af6053d1e300f4bc05b2412471d3cd17de6b/research/shannon-gilbreath-cap-nine-prime-eleven-mandatory-seams.md). The [confined span](https://github.com/eliottcassidy2000/math/blob/20aac2eec175238bce6e6436e6785f8311d3b676/research/fermat-gilbreath-wheel-mandatory-seams-sharp-large-prime-span.md) and [confined cell density](https://github.com/eliottcassidy2000/abstract-structures/blob/7602c427c56f4afe96ebf058cbfef4ea6c4eda3c/abstract-concepts/gilbreath-cap-nine-wheel-span-to-cell-density.md) proofs yield every internal crossing and a displacement-105, 18-cell anchor loop in each SCC.

There is precisely one ordered pair of distinct recurrent components joined by a directed path. Both have 29 states. Name them A then B in the direction of travel. There are exactly three bridge paths (start at the last A vertex; end at the first B vertex):
```
46518 -> 47181 -> 52815     gaps (1,5)
53781 -> 61818 -> 68187     gaps (8,7)
67518 -> 68181 -> 73815     gaps (1,5)
```
The common mandatory residues are 4,23,31,74,82,101. None is strictly skipped by any bridge. In particular a forbidden multiple that is mandatory in both components is still a global barrier for a route using this pair. Nevertheless the other stops on A and B are differently placed.

## The formula

For component C let S_C be its set of mandatory residues, and put T_C = {j in Z : qj mod 105 is in S_C}. Write prev_A(k) for the last member of T_A at or before k and next_B(k+1) for the first member of T_B at or after k+1. The exact leading constant is
```
H(q) = max( max_C largest circular gap of T_C mod 105 ,
            max_{0 <= k < 105} [ next_B(k+1) - prev_A(k) ] ).
```
The second term places the bridge strictly between k p and (k+1) p, using the last left stop on A and the first right stop on B.

**Upper bound.** The acyclic portions outside recurrent components have bounded length and displacement because they never revisit a projected state. A path using only one SCC is handled by the confined bound. For a path using both, for p > 15 a bridge can straddle at most one forbidden multiple. If it straddles none, place the cut in its own interval between adjacent multiples. If it straddles one, that multiple cannot be mandatory in both. Choose the interval immediately before it if it is mandatory in A, or immediately after it if it is mandatory in B (either if mandatory in neither). The computed left and right boundary stops still bound the corresponding portions: in the before case the B membership is absent, so moving the cut left across the multiple cannot introduce a new right stop; the after case is dual. This gives the span bound up to the bounded outer tails. Within each SCC, erase cycles from the projection. Each erased cycle has at most 6/35 times its displacement in edges, and the residual simple paths and bridges have bounded edge counts. This gives the cell upper bound.

**Lower bound.** The confined case is already realized by the anchor construction. For any k in the second term, translate any one of the three bridge paths (by a multiple of 105) into a bounded neighborhood of the midpoint of (kp,(k+1)p). It has clearance proportional to p for p sufficiently large. Choose a legal crossing edge in A at each interior multiple to its left after the A stop, and in B at each interior multiple to its right before the B stop. Such crossings exist because these multiples are not mandatory on the relevant side. Start and end at anchor phases a bounded distance inside the two stops, leaving room for the three initial stored gaps. Connect the prescribed edges and bridge endpoints by short routes via the anchor and enough whole 105-laps to realize the required displacements. The phase matches because the anchor round trip is exactly 105. Distinct reserved sites are separated by at least p/2 minus an absolute constant. The number of reserved sites is uniformly bounded (the stops are at most 210 periods of p apart), and each fixed route and edge costs bounded displacement. Hence all but O(1) displacement lies in 18-cell laps. The same constructed walk witnesses both lower bounds. Changing conventions to include the three initial gaps changes displacement only by O(1).

## Census and exact spot checks

Rows are p class : confined constant : global constant. The bridge contributes a genuine leading-order improvement, even though it never skips a shared mandatory residue.
```
1:36:36  2:29:29  4:28:28  8:20:35  11:18:18  13:27:27  16:57:57  17:19:21  
19:57:57  22:47:62  23:15:22  26:22:24  29:21:21  31:28:33  32:36:61  34:36:36  
37:27:27  38:36:36  41:21:21  43:19:34  44:24:32  46:28:30  47:15:22  52:18:21  
53:18:18  58:15:15  59:28:28  61:24:39  62:19:19  64:21:35  67:36:36  68:27:31  
71:36:36  73:36:36  74:28:28  76:21:22  79:22:26  82:15:21  83:47:48  86:57:57  
88:19:21  89:57:57  92:27:38  94:18:22  97:20:20  101:28:37  103:29:35  104:36:36
```
An independent lifted-graph DP gives (p, exact displacement, exact appended cells)
```
11 177 28; 113 3966 684; 127 7851 1350; 137 8322 1428;
149 4793 824; 233 5121 883; 1483 40031 6866; 1493 32841 5635.
```
Residue branch 0 is used in the spot checks. The other two branches are acyclic even before lifting and do not change the asymptotic formula.

## Replays

The first script constructs the SCCs, finds all outgoing paths from one SCC to another avoiding any recurrent store in between, and reproduces the leading coefficients. Internal states cannot recur outside the SCCs. The second script (reuse `build` from the first) constructs the full product graph only for the exact spot checks.

```js
const build=(R)=>{
const W=105,G=new Map(),mod=x=>(x%W+W)%W,gcd=(a,b)=>b?gcd(b,a%b):a,unit=x=>gcd(mod(x),W)===1,D=(a,b,c)=>Math.abs(Math.abs(a-b)-Math.abs(b-c)),id=(u,a,b,c)=>u*1000+100*a+10*b+c;
for(let u=0;u<W;u++)if(unit(u))for(let a=1;a<=9;a++)for(let b=1;b<=9;b++)for(let c=1;c<=9;c++)if(unit(u-c)&&unit(u-c-b)&&unit(u-c-b-a)&&D(a,b,c)%3===R){let out=[];for(let d=1;d<=9;d++)if(unit(u+d)&&D(b,c,d)%3===R&&D(a,b,c)!==D(b,c,d))out.push([id(mod(u+d),b,c,d),d]);G.set(id(u,a,b,c),out);}
let I=new Map(),L=new Map(),stack=[],on=new Set(),c=0,groups=[];
function go(v){I.set(v,c);L.set(v,c++);stack.push(v);on.add(v);
for(let [w]of G.get(v)){if(!I.has(w)){go(w);L.set(v,Math.min(L.get(v),L.get(w)));}else if(on.has(w))L.set(v,Math.min(L.get(v),I.get(w)));}
if(L.get(v)===I.get(v)){let arr=[],w;do{w=stack.pop();on.delete(w);arr.push(w);}while(w!==v);if(arr.length>1)groups.push(arr);}}
for(let v of G.keys())if(!I.has(v))go(v);
return {G,states:G.size,groups:groups.map(a=>{const S=new Set(a);return {states:a.sort((a,b)=>a-b),edges:a.flatMap(v=>G.get(v).filter(([w])=>S.has(w)).map(([w,d])=>[v,w,d]))};})};
};
const {G,groups}=build(0), u=v=>Math.floor(v/1000), mod=(x,n=105)=>(x%n+n)%n;
const sets=groups.map(g=>new Set(g.states)), S=groups.map(g=>[...new Set(g.states.map(u))].sort((a,b)=>a-b).filter(r=>g.edges.every(([v,w,d])=>mod(r-u(v))===0||mod(r-u(v))>=d)));
const bridges=[];
for(let i=0;i<sets.length;i++)for(let j=0;j<sets.length;j++)if(i!==j){
 const paths=[]; function rec(v,V,seq,d){for(const [w,h]of G.get(v)){if(sets[i].has(w)||V.has(w))continue;let B=[...seq,[v,w,h]];if(sets[j].has(w))paths.push(B);else if(!sets.some(T=>T.has(w)))rec(w,new Set([...V,w]),B,d+h);}}
 for(const v of sets[i])rec(v,new Set([v]),[],0);
 if(paths.length)bridges.push({i,j,paths});
}
let rows=[];
for(let p=1;p<105;p++)if(![3,5,7].some(q=>p%q===0)){
 const turn=S.map(s=>Array.from({length:105},(_,j)=>s.includes(p*j%105)));
 const prev=(a,j)=>{while(!a[mod(j)])--j;return j;},next=(a,j)=>{while(!a[mod(j)])++j;return j;};
 const g=turn.map(a=>Math.max(...a.flatMap((b,j)=>b?[next(a,j+1)-j]:[])));
 for(const {i,j,paths} of bridges){
  const skip=new Set(paths.flatMap(path=>path.flatMap(([v,w,d])=>Array.from({length:d-1},(_,k)=>mod(u(v)+k+1)))));
  const room=Array.from({length:105},(_,k)=>next(turn[j],k+1)-prev(turn[i],k));
  const jump=Array.from({length:105},(_,k)=>skip.has(p*k%105)?next(turn[j],k+1)-prev(turn[i],k-1):0);
  rows.push({p,g:Math.max(...g),gap:Math.max(...room),jump:Math.max(...jump),ij:[i,j],arg:jump.map((x,k)=>[x,k]).filter(([x])=>x&&x===Math.max(...jump))});
 }
}
const global = rows.map(r=>[r.p,r.g,Math.max(r.g,r.gap)]);
if(global.length!==48 || global.filter(([p,g,h])=>h>g).length!==24 ||
   Math.max(...global.map(a=>a[2]))!==62 ||
   rows.some(r=>r.jump>r.gap)) throw Error("table");
console.log(JSON.stringify({S,bridges,global}));
```
```js

const {G}=build(0); const a=[...G.keys()], ix=new Map(a.map((u,i)=>[u,i])), L=a.map(u=>G.get(u).map(([v,d])=>[ix.get(v),d]));
function check(p){
 const Z=a.length*p, D=new Uint8Array(Z), A=new Uint8Array(Z),Q=new Int32Array(Z),S=new Int32Array(Z),C=new Int32Array(Z);
 let h=0,t=0,n=0,ds=0,cs=0;
 for(let i=0;i<a.length;i++){let z=a[i],c=z%10,b=Math.floor(z/10)%10,d=Math.floor(z/100)%10;for(let x=1;x<p;x++)if(x!==c%p&&x!==(c+b)%p&&x!==(c+b+d)%p){A[i*p+x]=1;n++;}}
 for(let i=0;i<a.length;i++)for(let x=1;x<p;x++)if(A[i*p+x])for(const [j,d]of L[i]){const s=j*p+(x+d)%p;if(A[s])D[s]++;}
 for(let v=0;v<Z;v++)if(A[v]&&!D[v])Q[t++]=v;
 while(h<t){const u=Q[h++],x=u%p,i=(u-x)/p;for(const [j,d]of L[i]){const v=j*p+(x+d)%p;if(!A[v])continue;S[v]=Math.max(S[v],S[u]+d);C[v]=Math.max(C[v],C[u]+1);ds=Math.max(ds,S[v]);cs=Math.max(cs,C[v]);if(--D[v]===0)Q[t++]=v;}}
 if(t!==n)throw Error("cycle");return [p,ds,cs];
} console.log([11,113,127,137,149,233,1483,1493].map(check));
```
