# Phase-wide sparse contraction barriers on two marked half-circle prefixes

Two exact conclusions at R=2187/2048. The original ordered filters (4,22,26),(5,18,23),(8,11,19), each first two positive and last negative, admit no fourth contracting integer polynomial of mass <=9 on **any irrational phase** supporting that prefix; hence mass >=11. The redesigned four-filter prefix has the stronger [phase-independent jump-height obstruction through mass11](https://github.com/eliottcassidy2000/math/commit/f566b859cab2d6a6c395d70c79e67b3abd3cee8d), hence mass >=13, without occupancy tests. Neither is a physical integer Collatz theorem.

First, sweep all phase order walls m/(2k), k<=degree(J), with reduced denominators including odd denominators. One mediant in each distinct open interval gives a complete exact ordering of j beta and half-turn+j beta. The original prefix has 2852 chambers and its legal irrational set is (3/80,1/26) union (25/26,77/80). The redesigned prefix has 3320 chambers and legal irrational set (3/56,2/37) union (35/37,53/56). Reflecting beta exchanges the two intervals and takes half-circle orientation to its complement (or translate), preserving binarity of P when P(1)=1.

Second, use the phase-independent descending jump-height pruning algorithm from the preceding link. For the original prefix, normalized contracting shapes whose cumulative polynomial has height<=1 are exactly 2,56,1367,32504 for masses3,5,7,9; max spans 18,90,227,377 respectively. All branch cap-hit counts zero. Mass-nine branch node counts [2,134,1538,9678,44879,175077,580859,1574236,2779993]. This step is necessary but not sufficient for binary legality. In particular the older five-mass 216576 normalized candidates need only 56 phase checks each after algebraic pruning.

Third, test signed occupancy on the remaining candidate bank. Refining (3/80,1/26) through degree 68+227 gives 50 chambers, and there are zero legal mass3/5/7 completions across all 50. Refining through 68+377 gives 116 chambers. Build a trie of descending offsets relative to highest exponent for the 32504 mass9 candidates. At each trie node, the current signed occupancy T must satisfy -p<=T<=1+n with p,n remaining unit signs. This is an exact necessary condition on each cell of the rational mediant circle. The shared trie visits just 263048 children across all 116 chambers, not 3.77 million leaf checks. No legal completion. Phase boundaries are rational and excluded by the irrational hypothesis. Direct phase order-wall generation includes fractions of odd reduced denominator; no accidental rational tie is accepted. 

## Replay (exact BigInt bitsets and integer phase fractions)
```js
function universalJump(pos,neg,filters,cap=512){
 const M=2187n,D=2048n,mp=[1n],dp=[1n];for(let j=1;j<=cap;j++){mp.push(mp[j-1]*M);dp.push(dp[j-1]*D)}
 const J=filters.reduce((a,f)=>{let z=new Map;for(let [i,c] of a)for(let [j,d]of f)z.set(i+j,(z.get(i+j)||0)+c*d);return [...z].filter(x=>x[1])},[[0,1]]);const H=Math.max(...J.map(z=>z[0])),rev=J.map(([i,c])=>[H-i,c]);const A=new Int8Array(cap+H+1);
 let visits=Array(pos+neg).fill(0),prunes=Array(pos+neg).fill(0),capHits=0,maxJ=0,maxSpan=0,found=[],cnt=0;
 const add=(k,s)=>{for(let [i,c]of rev)A[k+i]+=s*c};
 function fn(st,q,k,p,n){
 let r=p+n;visits[st.length-1]++;if(!r){if(q<=-dp[k]||q>=dp[k])return;for(let j=k;j<=k+H;j++)if(Math.abs(A[j])>1){prunes[st.length-1]++;return}cnt++;maxSpan=Math.max(maxSpan,k);found.push(st.map(([j,s])=>[k-j,s]));return}
 let lim=cap;for(let j=k;j<=k+H;j++)if(Math.abs(A[j])>1){lim=Math.min(lim,j);break}
 for(let j=k;j<=lim;j++){let partial=q*mp[j-k];if((partial<0n?-partial:partial)>=BigInt(r+1)*dp[j])break;maxJ=Math.max(maxJ,j);if(j===cap)capHits++;let last=st.at(-1)[1];if(p&&(j!==k||last===1)){add(j,1);fn(st.concat([[j,1]]),partial+dp[j],j,p-1,n);add(j,-1)}if(n&&(j!==k||last===-1)){add(j,-1);fn(st.concat([[j,-1]]),partial-dp[j],j,p,n-1);add(j,1)}}
 }
 add(0,1);fn([[0,1]],1n,0,pos-1,neg);add(0,-1);add(0,-1);fn([[0,-1]],-1n,0,pos,neg-1);add(0,1);
 return {cap,visits,prunes,capHits,maxJ,maxSpan,cnt,found}
}
function exactChambers(lon,lod,hin,hid,degree){const gcd=(a,b)=>b?gcd(b,a%b):a;let map=new Map;for(let k=1;k<=degree;k++){let d=2*k;for(let n=Math.floor(lon*d/lod)+1;n*hid<hin*d;n++){if(n*lod<=lon*d)continue;let g=gcd(n,d),a=n/g,b=d/g;map.set(`${a}/${b}`,[a,b])}}let a=[...map.values(),[lon,lod],[hin,hid]];a.sort((x,y)=>x[0]*y[1]-x[1]*y[0]);return a.slice(1).map((v,i)=>[a[i][0]+v[0],a[i][1]+v[1]])}
function legalPhaseIntervals(filters,H){let map=new Map;for(let k=1;k<=H;k++)for(let n=0;n<=2*k;n++){let d=2*k,g=gcd(n,d);map.set(`${n/g}/${d/g}`,[n/g,d/g])}let walls=[...map.values()].sort((x,y)=>x[0]*y[1]-x[1]*y[0]),out=[];for(let l=0;l+1<walls.length;l++){let a=walls[l][0]+walls[l+1][0],b=walls[l][1]+walls[l+1][1],N=2*b,mask=(1n<<BigInt(N))-1n,rot=(x,k)=>{let s=BigInt(((2*a*k)%N+N)%N);return ((x<<s)|(x>>(BigInt(N)-s)))&mask};let x=(1n<<BigInt(b))-1n,ok=true;for(let [i,j,k]of filters){let A=rot(x,i),B=rot(x,j),C=rot(x,k);if((A&B&~C)|(~A&~B&C)){ok=false;break}x=A^B^C}if(ok){if(out.length&&out.at(-1)[1]===l)out.at(-1)[1]=l+1;else out.push([l,l+1])}}
return {n:walls.length-1,intervals:out.map(([i,j])=>[walls[i],walls[j]])}}
const A=[[[4,1],[22,1],[26,-1]],[[5,1],[18,1],[23,-1]],[[8,1],[11,1],[19,-1]]];
let rows=[3,5,7,9].map(m=>({m,...universalJump((m+1)/2,(m-1)/2,A)}));
console.log(legalPhaseIntervals([[4,22,26],[5,18,23],[8,11,19]],68));
function phaseTrieTest(row){let m=row.m,pos=(m+1)/2,neg=(m-1)/2,off=neg,levels=m+1,ch=exactChambers(3,80,1,26,68+row.maxSpan);
let root={p:pos,n:neg,children:new Map(),term:null};for(let terms of row.found){let cur=root,h=terms[0][0];for(let [j,s]of terms){let k=h-j,key=k+':'+s;if(!cur.children.has(key))cur.children.set(key,{p:cur.p-(s===1),n:cur.n-(s===-1),k,s,children:new Map()});cur=cur.children.get(key)}cur.term=terms}
let found=[],checks=0;for(let [a,b] of ch){let N=2*b,mask=(1n<<BigInt(N))-1n,rot=(x,k)=>{let s=BigInt(((k*2*a)%N+N)%N);return ((x<<s)|(x>>(BigInt(N)-s)))&mask};let x=(1n<<BigInt(b))-1n;for(let [i,j,k]of [[4,22,26],[5,18,23],[8,11,19]]){let u=rot(x,i),v=rot(x,j),w=rot(x,k);if((u&v&~w)|(~u&~v&w))throw Error('old phase illegal');x=u^v^w}let cache=Array.from({length:row.maxSpan+1},(_,j)=>rot(x,-j));
 function loop(node,A){if(node.term){found.push({a,b,terms:node.term});return}for(let v of node.children.values()){checks++;let z=cache[v.k],other=mask^z,C=Array(levels).fill(0n),ok=true;for(let i=0;i<levels;i++)if(A[i]){C[i]|=A[i]&other;if(i+v.s>=0&&i+v.s<levels)C[i+v.s]|=A[i]&z;else if(A[i]&z)throw Error('overflow')};for(let i=0;i<off-v.p;i++)if(C[i]){ok=false;break}for(let i=off+2+v.n;i<levels;i++)if(C[i]){ok=false;break}if(ok)loop(v,C)}}
 let A=Array(levels).fill(0n);A[off]=mask;loop(root,A);}
 return {m,chambers:ch.length,checks,found};}
for(let row of rows)console.log(phaseTrieTest(row));
```

The transfer is a two-stage certificate: local coefficient height is phase-independent and prunes branches; ordered boundary labels and the signed occupancy strip retain phase geometry. This parallels the [July 15 archive warning that an affine signed sheet quotient is not a metric quotient](https://github.com/eliottcassidy2000/math/blob/6cb892f2cb39cf37057a0d2aaa992a4e45574c3f/00-navigation/SESSION-LOG.md#L8831-L8862). A rational tie can fake binarity, so chamber representatives must be strictly inside the complete arrangement, not merely plausible grid points. This proof is finite exact sparse-symbol analysis, not an integer orbit construction or unrestricted infinite renewal impossibility.
