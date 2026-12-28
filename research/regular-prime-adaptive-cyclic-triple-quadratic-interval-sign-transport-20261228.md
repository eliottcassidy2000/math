# Quadratic adaptive cyclic-triple reconstruction of regular prime tournaments

A named cyclic-triple query returns one bit: whether the three named vertices induce a directed cycle. Let T be an unknown labeled regular prime tournament of odd order n≥5; every outdegree is m=(n−1)/2. The target is its named full orientation modulo the literal global converse, not isomorphism with arbitrary relabeling.

**Theorem.** There is a deterministic adaptive algorithm using O(n²) such binary queries, with no root-arc orientation bits given. In particular the earlier branch-by-branch O(n²·2^(k−1)) method, where k is the number of rooted link components, can be replaced by a shared quadratic bank and at most k−1 additional one-bit sign queries. Combined with the elementary paired-regular-prime injection [proof](https://github.com/eliottcassidy2000/each-problem/commit/0f35586ed5ecb887d4e56d5d4fb3e8f070ede750), this gives worst-case Θ(n²) adaptive query complexity. No optimal leading constant is asserted.

## 1. Query the root, and a common four-triple bank

Choose r and query all binom(n−1,2) triples containing it. Its cyclic-triple link consists of edges O→I between its unknown two shores, O=r's outneighbors and I=r's inneighbors. Each component of the link is connected and bipartite, with a nonempty shore on either side: regularity forbids isolated vertices (an O vertex with no wins into I would have at most m−1 wins, likewise an I vertex with no loss to O would have too many). Choose an arbitrary representative bipartition at each component and a spanning tree of its link. The only missing information about r's orientations is one relative sign per component.

For every pair of components, query the four triples on the union of one link tree edge from each component, for every pair of tree edges. Each tree has c_i−1 edges; hence the entire four-triple bank costs at most 4Σ_{i<j}(c_i−1)(c_j−1)≤2(n−1)² queries. Queries need not be repeated.

For one such quartet, write a,b in component A and c,d in B in the chosen representative shore order. Let x,y,z,w be cyclic indicators on abc,abd,acd,bcd. Under the **same relative sign** (we may globally converse to make a,c in O), known directed arcs form a→b→c→d→a. Thus
\[
x+z=1,\quad y+w=1.
\]
Under **opposite relative sign** we instead have a→b→d→c→a, so
\[
y+z=1,\quad x+w=1.
\]
These are exact: each pair tests the opposite orientations of one unknown same-shore diagonal. Both hypotheses remain possible iff x=y and z=w=1−x. Otherwise the quartet determines the relative sign bit uniquely. Call a component pair decisive if some queried quartet determines it. On every decisive pair we can therefore read all same-shore arcs from the same bank (every vertex is on a tree edge). Record the decisive graph D on component indices, with its verified relative-sign relations. Consistency is automatic because the queries came from T.

## 2. The nondetermining quartet pairs are completely rigid

Suppose a component pair is not decisive. Work in the actual shore labels. On every pair of tree edges a→b and c→d with a,c∈O, b,d∈I, common feasibility says x=y, equivalently c→a iff b→d. Hold c,d fixed and follow the connected tree in A: all a in O_A have the same orientation toward c, and all b in I_A the opposite corresponding orientation toward d. Follow the connected tree in B to get uniform same-shore orientation between the two components, opposite in the two shores.

Moreover this orientation is *forced by sizes*. For a component A with a sites in O, b in I, and e link edges, the number of losses from O_A to O outside A equals e−a(a+1)/2. The number of wins from I_A to I outside A equals e−b(b+1)/2. Both follow by summing the regular scores, since O_A has no winning cross contact outside I_A and I_A wins every unmatched cross contact. If a nondetermining B beats A uniformly on O (and loses uniformly on I), these budgets give
\[
a\,a_B\le e-a(a+1)/2,\qquad b\,b_B\le e-b(b+1)/2.
\]
Use e≤ab and divide by the positive a,b to deduce c_B=a_B+b_B≤(a+b)/2−1=c_A/2−1. In particular if c_A≤c_B, B cannot beat A on O.

Sort components by increasing c_i (arbitrary order for ties). Therefore every nondetermining pair A<B is exactly ordered by the size order on O, and oppositely ordered on I. This determination holds independently of the unknown sign choices; cross-shore unmatched arcs always run I→O.

For decisive A<B, at least one of the same-shore arcs must violate those size-ordered baseline directions: if all were the baseline, all quartets would have both feasible sign hypotheses. We may read a specific such anomalous arc from the bank using the known relative sign of A,B within its connected component of D. Its two endpoints lie in the same shore.

## 3. A single-bit interval transport resolves remaining sign hypotheses

For a decisive pair A<C and any B strictly between them which lies in a different connected component of D, both A,B and B,C are nondetermining. All their same-shore arcs are therefore size-ordered as above. Choose an actual anomalous same-shore arc between A,C. Under the arbitrary global sign of their D-component it is either c→a on O (reverse of smaller-to-larger), or a→c on I (reverse of larger-to-smaller).

For any fixed vertex b∈B, query the triple abc. If b lies on the **same** shore as the anomalous endpoints, the two size-ordered arcs through b make a directed cycle. If b lies on the opposite shore, the unmatched-cross rule makes it dominate or lose to both endpoints, so the triangle is transitive. Thus this one cyclic-triple bit determines B's shore sign *relative to the sign of the D-component of A,C*. The rule is unchanged by global converse. No individual root-arc query is used.

Form an enlarged sign-constraint graph by connecting every such intermediate component to A (skip vertices already in its D-component). This graph is connected. Indeed every cut between consecutive size-sorted components must be crossed by at least one decisive pair. Otherwise all crossing component pairs are nondetermining, hence uniform size-ordered on O and oppositely on I; together with the unmatched cross arcs, the root plus *all* vertices of the initial component segment is a proper nontrivial module, contradicting primeness. A decisive edge crossing the cut provides an interval whose every component is connected in the enlarged graph (intermediate ones either already connected in D, or joined by the one-bit rule). Therefore each consecutive pair of indices lies in a connected interval, and the enlarged graph is connected.

We need not query all interval transports: select a spanning tree of the connected enlarged graph after contracting the known D-components. At most k−1 queries suffice to determine all signs modulo global converse. Their anomalous witness edges and intermediate vertices can be chosen from the already-read bank.

## 4. Finish by directed-path inference

Once signs are known, all root arcs and cross-shore arcs are known (by the original root link bits). Repeatedly choose an unknown arc uv with a directed two-edge path u→w→v or v→w→u through already-known arcs. Its cyclic-triple bit determines uv exactly, so each such query resolves one new arc.

If unresolved arcs remain and no such path exists, consider their undirected graph. Any nontrivial connected component lies inside one shore, hence is proper. Each outside vertex has all arcs to that component known; for the endpoints u,v of any unresolved edge in the component, their arcs to the outside vertex must point in the same relative direction (else there is a queryable directed two-path). Connectedness propagates uniformity to every member. The component is thus a module of T, impossible. The inference process must finish with at most binom(n,2) further bits.

Total: binom(n−1,2)+4Σ_{i<j}(c_i−1)(c_j−1)+(k−1)+binom(n,2)≤3n²+O(n) queries. The argument uses primeness both to connect the interval sign constraints and to finish the unknown-arc closure. Regularity is essential in ordering the nondetermining component pairs by their size. For the extremal k-component examples on 5·3^(k−1) vertices the initial rooted observations genuinely admit 2^(k−1) relative shore assignments, as proved [here](https://github.com/eliottcassidy2000/math/commit/40e7f88db49069768f146a2529d2e54502d8cd23), yet only k−1 extra transport bits are needed after the common quadratic bank.

## Context and independent tests

The full named cyclic-triple bank characterizes prime tournaments up to converse ([Boussaïri–Ille–Lopez–Thomassé, The C3 structure of tournaments](https://perso.ens-lyon.fr/stephan.thomasse/liste/bilt.pdf)). We use the local bit constraints and regular scores instead of querying every triple. Related archived ideas: [rooted observation graph](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb), [regular carousel shore repair](https://github.com/eliottcassidy2000/each-problem/commit/d672b44fac58ecce0486c7a8341e397ceed0202a), and [class spectral projection S191](https://github.com/eliottcassidy2000/math/commit/2c2e4917d0f26d05404960fe766560bafb23385f). The new step is interval transport for binary shore signs across the nondetermining size-ordered pairs. This solves the adaptive quadratic-order question under the stated promises, not arbitrary nonregular prime boards, full nonadaptive compression, or an unrestricted conjecture.

## Independent executable oracle replay

Tested 125 actual prime regular tournaments: the four extremal root-link boards of sizes 5,15,45,135, 120 successive complementary-pair extensions of the 15-site seed, and a special 79-site three-component test below. The solver takes only cyclic triple answers (it accesses the hidden adjacency matrix only inside the oracle and to verify its final orientation); all reconstructed edges agree with the hidden board or its global converse. Exact query counts for the extremal sizes are respectively 8,179,2056,20108. On those boards the decisive graph already connects all component signs. Across the 125 tests the solver made 67,260 distinct oracle calls.

To test genuine interval transport, construct three matched shore groups of sizes (3,9,27), with regular carousel interiors, forward O order/backward I order, and every matched root-link block K minus its perfect matching. Reverse only the directed four-cycle from O_1[0] through O_3[0], I_3[1], I_1[0] back to O_1[0]. This fills one missing first-block contact and removes one third-block contact, preserving all scores. The rooted link has three connected components. Direct pair-module closure checks primeness, and the decisive graph has component {1,3} with component {2} isolated. The interval transport requires exactly one further relative-sign query and reconstruction completes in 6,689 distinct queries. Thus the bridge step is not just an abstract contingency or an artifact of the extremal family.

```javascript

function build(k){let sizes=[2];for(let i=1;i<k;i++)sizes.push(5*3**(i-1));let m=sizes.reduce((a,b)=>a+b,0),n=2*m+1,O=[],I=[],p=1;for(let s of sizes){O.push(Array.from({length:s},(_,i)=>p+i));p+=s}for(let s of sizes){I.push(Array.from({length:s},(_,i)=>p+i));p+=s}let A=Array.from({length:n},()=>new Uint8Array(n));function arc(a,b){A[a][b]=1;A[b][a]=0}for(let i=0;i<k;i++){for(let a of O[i])arc(0,a);for(let a of I[i])arc(a,0);for(let L of [O[i],I[i]])for(let a=0;a<L.length;a++)for(let b=a+1;b<L.length;b++){if(L.length===2||b-a<=(L.length-1)/2)arc(L[a],L[b]);else arc(L[b],L[a])}for(let j=0;j<k;j++)for(let a of O[i])for(let b of I[j]){if(i===j)arc(a,b);else arc(b,a)}}
for(let i=0;i<k;i++)for(let j=i+1;j<k;j++){for(let a of O[i])for(let b of O[j])arc(a,b);for(let a of I[i])for(let b of I[j])arc(b,a)}
// On O: selected port 0, including the 2-block winner; on I: port 1 in the 2-block (loser), otherwise 0.
let op=O.map(L=>L[0]),ip=I.map((L,i)=>L[i===0?1:0]);
if(k===1){arc(ip[0],op[0])}else{for(let i=0;i<k-1;i++){arc(op[i+1],op[i]);arc(ip[i],ip[i+1])}arc(ip[k-1],op[k-1])}
return A}

function solve(A){let n=A.length,H=Array.from({length:n},()=>[]),cache=new Map,queries=0;function ask(a,b,c){let key=[a,b,c].sort((x,y)=>x-y).join();if(!cache.has(key)){cache.set(key,+(A[a][b]===A[b][c]&&A[b][c]===A[c][a]));queries++}return cache.get(key)}
for(let u=1;u<n;u++)for(let v=u+1;v<n;v++)if(ask(0,u,v)){H[u].push(v);H[v].push(u)}let col=new Int8Array(n).fill(-1),comp=[],cid=new Int32Array(n).fill(-1),parent=new Int32Array(n).fill(-1);for(let u=1;u<n;u++)if(col[u]<0){let q=[u],tree=[];col[u]=0;let C=comp.length;cid[u]=C;for(let v of q)for(let w of H[v])if(col[w]<0){col[w]=1-col[v];cid[w]=C;parent[w]=v;if(parent[v]===-1)parent[v]=w;tree.push(col[v]===0?[v,w]:[w,v]);q.push(w)}comp.push({q,tree})}comp.sort((a,b)=>a.q.length-b.q.length);for(let i=0;i<comp.length;i++)for(let v of comp[i].q)cid[v]=i;
let k=comp.length,D=Array.from({length:k},()=>[]),ds=[];for(let i=0;i<k;i++)for(let j=i+1;j<k;j++){let sign=-1;for(let [a,b] of comp[i].tree)for(let [c,d] of comp[j].tree){let x=ask(a,b,c),y=ask(a,b,d),z=ask(a,c,d),w=ask(b,c,d),same=x+z===1&&y+w===1,opp=y+z===1&&x+w===1;if(!same&&!opp)throw Error('contradiction');if(same!==opp){let s=same?0:1;if(sign!==-1&&sign!==s)throw Error('parity');sign=s}}if(sign>=0){D[i].push([j,sign]);D[j].push([i,sign]);ds.push([i,j])}}
let f=new Int8Array(k).fill(-1),groups=new Int8Array(k).fill(-1),g=0;for(let i=0;i<k;i++)if(f[i]===-1){let q=[i];f[i]=0;groups[i]=g;for(let a of q)for(let [b,s] of D[a]){if(f[b]===-1){f[b]=f[a]^s;groups[b]=g;q.push(b)}else if(f[b]!== (f[a]^s))throw Error('D conflict')}g++}
let edges=[];for(let [i,j] of ds){let found=null;for(let a of comp[i].q){for(let c of comp[j].q)if((col[a]^f[i])===(col[c]^f[j])&&ask(a,parent[a],c)){found=[a,c];break}if(found)break}if(!found)throw Error('no anomaly');for(let l=i+1;l<j;l++)if(groups[l]!==groups[i])edges.push([i,l,found])}
let R=Array.from({length:k},()=>[]),p=Array.from({length:g},(_,i)=>i);function find(i){while(i!==p[i])i=p[i];return i}for(let [i,j] of ds) {let s=f[i]^f[j];R[i].push([j,s]);R[j].push([i,s])}
let transfers=0;for(let [i,l,[a,c]] of edges){let x=find(groups[i]),y=find(groups[l]);if(x===y)continue;p[x]=y;let b=comp[l].q[0],bit=ask(a,b,c),rel=col[a]^col[b]^(1-bit);R[i].push([l,rel]);R[l].push([i,rel]);transfers++}let sg=new Int8Array(k).fill(-1),q=[0];sg[0]=0;for(let i of q)for(let [j,s] of R[i])if(sg[j]===-1){sg[j]=sg[i]^s;q.push(j)}else if(sg[j]!== (sg[i]^s))throw Error('R conflict');if(q.length!==k)throw Error('not connected');
let B=Array.from({length:n},()=>new Int8Array(n).fill(-1));let set=(i,j,v)=>{B[i][j]=v;B[j][i]=1-v};let shore=i=>col[i]^sg[cid[i]];for(let i=1;i<n;i++)set(0,i,+!shore(i));for(let i=1;i<n;i++)for(let j=i+1;j<n;j++)if(shore(i)!==shore(j)){let cyc=ask(0,i,j);set(i,j,shore(i)?1-cyc:cyc)}
let extra=0;while(true){let pending=0,changed=0;for(let i=1;i<n;i++)for(let j=i+1;j<n;j++)if(B[i][j]===-1){pending++;for(let w=0;w<n;w++)if(w!==i&&w!==j&&B[i][w]!==-1&&B[w][j]!==-1&&B[i][w]===B[w][j]){let z=ask(i,w,j),v=B[i][w]?!z:z;set(i,j,+v);changed++;extra++;break}}if(!pending)break;if(!changed)throw Error('stall')}
let same=B[0][1]===A[0][1];for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i!==j&&B[i][j]!== (same?A[i][j]:1-A[i][j]))throw Error('wrong');return {n,k,groups:g,transfers,queries,extra}}
let tests=[1,2,3,4].map(k=>solve(build(k)));
let seed=1234567;function rand(){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0}
function extend(A){let n=A.length,m=(n-1)/2,x=n,y=n+1,v=Array.from({length:n+2},(_,i)=>Array.from({length:n+2},(_,j)=>i<n&&j<n?A[i][j]:0)),l=Array.from({length:n},(_,i)=>i);for(let i=n-1;i>0;i--){let j=rand()%(i+1);[l[i],l[j]]=[l[j],l[i]]}let S=new Set(l.slice(0,m));for(let i=0;i<n;i++){let b=+S.has(i);v[x][i]=b;v[i][x]=1-b;v[y][i]=1-b;v[i][y]=b}v[x][y]=1;return v}
for(let trial=0;trial<20;trial++){let A=build(2);for(let j=0;j<6;j++){A=extend(A);tests.push(solve(A))}}

function bridgeBoard(){let sz=[3,9,27],m=39,n=79,O=[],I=[],next=1;for(let s of sz){O.push(Array.from({length:s},()=>next++))}for(let s of sz)I.push(Array.from({length:s},()=>next++));let A=Array.from({length:n},()=>new Uint8Array(n));function arc(a,b){A[a][b]=1;A[b][a]=0}for(let i=0;i<3;i++){for(let x of O[i])arc(0,x);for(let x of I[i])arc(x,0);for(let S of [O[i],I[i]])for(let a=0;a<S.length;a++)for(let b=a+1;b<S.length;b++)if(b-a<=(S.length-1)/2)arc(S[a],S[b]);else arc(S[b],S[a]);for(let j=0;j<3;j++)for(let a=0;a<O[i].length;a++)for(let b=0;b<I[j].length;b++)if(i===j&&a!==b)arc(O[i][a],I[j][b]);else arc(I[j][b],O[i][a])}
for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){for(let a of O[i])for(let b of O[j])arc(a,b);for(let a of I[i])for(let b of I[j])arc(b,a)}
let q=[O[0][0],O[2][0],I[2][1],I[0][0]];for(let j=0;j<4;j++){let a=q[j],b=q[(j+1)%4];if(!A[a][b])throw Error('cycle');arc(b,a)}
for(let row of A)if(row.reduce((a,b)=>a+b,0)!==m)throw Error('regular');
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let S=new Set([i,j]),q=[i,j];for(let l=1;l<q.length;l++)for(let w=0;w<n;w++)if(!S.has(w)&&A[w][i]!==A[w][q[l]]){S.add(w);q.push(w)}if(q.length!==n)throw Error('module')}
return A}
let bridge=solve(bridgeBoard());tests.push(bridge);
console.log({bridge,tests:tests.length,extremizers:tests.slice(0,4),maxGroups:Math.max(...tests.map(x=>x.groups)),maxTransfers:Math.max(...tests.map(x=>x.transfers)),totalQueries:tests.reduce((s,x)=>s+x.queries,0)})

```
