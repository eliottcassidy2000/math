# No new three-count bilateral seeds at orders eight and nine

**FINITE-EXACT.** Extend [Hadamard's bilateral tower and seven-vertex triple](https://github.com/eliottcassidy2000/math/blob/76dbda768c2dce81062146f1e911d59836532f19/research/hadamard-chan-pak-bilateral-tower-persistent-count-windows.md) using the [marked carry versus quotient distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/24b5bd4a3ccb1d7f060fcacffb134184579c145f/abstract-concepts/marked-tournament-dyadic-lock-and-odd-quotient-steering.md). A carry is the six named statistics (I,O,W,E,S,P); a window is a maximal sequence of consecutive odds in one carry class. These are windows of exact counts, not residues.

| Rooted order | Carry classes | Singleton windows | Pair windows | Triple windows | Larger windows |
|---:|---:|---:|---:|---:|---:|
| 8 | 52,404 | 52,646 | 64 | 8 | 0 |
| 9 | 1,695,490 | 1,697,692 | 326 | 24 | 0 |

**Every** order-eight triple is obtained, as a carry-and-window pair, by one common move from the seven-vertex 135–139 seed or its converse. Every order-nine triple is obtained by one move from an order-eight triple. Thus larger cores through order nine did not add a genuinely new triple in this marked sense, even though there are many new pair windows and the span of a single carry class rises from 40 to 204. A span is not a filled interval: the maximal order-nine span is the two counts 2,201 and 2,405 (carry 3766,4111,7360,274,243,517). Examples of strong order-eight triples are 279,281,283 and 423,425,427. This does not rule out an order-ten seed or a different tower with overlapping windows.

## Factor once at the deleted root

Use the ordinary count P of the marked deletion Q and reuse its start/end vectors s,e and oriented two-cover table C. Given A the in-neighbors of the old root and B its out-neighbors (complements), the new h is e(A)+s(B)+C(A,B). For the incoming-relaxed, outgoing-relaxed, and doubly relaxed counts use the same formula with A=V(Q), B=V(Q), or both, respectively. The original root end and start counts are e(A),s(B). This follows by cutting at the root, allowing an empty left or right block but never both. In particular the doubly relaxed count is constant over each deletion host. The [oriented cut register](https://github.com/eliottcassidy2000/abstract-structures/blob/8cce1068f191bc135682239e0536082493b22986/concepts/rooted-size-change/chan-pak-two-marker-seam-recovers-oriented-cut-register.md) therefore compiles a whole family of seeds without repeating Hamilton DP for each root orientation.

## Replay

Save the [pinned 456 seven-vertex deletion representatives](https://github.com/eliottcassidy2000/math/blob/1e1a01137d28a0f2b6b9d4bbae046dfbec69f958/05-knowledge/results/n7_class_reps_boxeph_S152.txt) as reps.txt and run the following with Node. Masks use reversed-arc bits for i<j in lexicographic order; witnesses store (H,deletion mask, root out-neighbor mask), where the root is appended last. Canonicalization orders all vertices by score and minimizes across permutations of each tied score class; it counts 6,880 order-eight isomorphism classes. Enumerating all root incidences over each representative covers every rooted tournament without requiring distinct rooted labelings. The order-nine run groups by P for memory only, since carry equality implies matching P.

```js

function oldData(n,mask){
 const A=Array.from({length:n},()=>Array(n).fill(0));let bit=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){A[j][i]=(mask>>>bit++)&1;A[i][j]=1-A[j][i]}
 const z=(1<<n)-1,E=Array.from({length:z+1},()=>Array(n).fill(0)),S=E.map(x=>x.slice()),P=A.map(x=>x.map(()=>0));
 for(let i=0;i<n;i++)E[1<<i][i]=S[1<<i][i]=1;
 for(let w=1;w<=z;w++)for(let i=0;i<n;i++)if(w>>i&1)for(let j=0;j<n;j++)if(!(w>>j&1)){E[w|1<<j][j]+=E[w][i]*A[i][j];S[w|1<<j][j]+=S[w][i]*A[j][i]}
 for(let w=1;w<z;w++)for(let i=0;i<n;i++)if(E[w][i])for(let j=0;j<n;j++)if(S[z^w][j])P[i][j]+=E[w][i]*S[z^w][j]
 const sum=x=>x.reduce((a,b)=>a+b,0),p=sum(E[z]),R=P.map(sum),C=P.map((v,j)=>sum(P.map(x=>x[j]))),W=2*p+sum(R);
 return {A,E:E[z],S:S[z],P,p,R,C,W};
}
function sweep(n,reps){
 const m=new Map();
 for(let b of reps){
 const d=oldData(n,b),z=(1<<n)-1;
 for(let a=0;a<=z;a++){
 let e=0,s=0,h=0,I=d.p,O=d.p;
 for(let i=0;i<n;i++)if(!(a>>i&1)){e+=d.E[i];O+=d.R[i];for(let j=0;j<n;j++)if(a>>j&1)h+=d.P[i][j];}
 else{s+=d.S[i];I+=d.C[i];}
 I+=s;O+=e;h+=e+s;
 const k=[I,O,d.W,e,s,d.p].join(",");
 if(!m.has(k))m.set(k,new Map());
 m.get(k).get(h)||m.get(k).set(h,[b,a]);
 }}
 let hist={},best=[],max=0, f=[],maxSpan=0,exSpan=[];
 for(let [k,v] of m){
 const hh=[...v.keys()].sort((a,b)=>a-b);let i=0;
 while(i<hh.length){let j=i+1;while(j<hh.length&&hh[j]===hh[j-1]+2)j++;
 let l=j-i;hist[l]=(hist[l]||0)+1;
 if(l>=max){if(l>max){max=l;best=[];}best.push([k,hh.slice(i,j).map(a=>[a,...v.get(a)])]);}
 i=j;}
 let span=hh.at(-1)-hh[0];if(span>maxSpan){maxSpan=span;exSpan=[k,hh.map(a=>[a,...v.get(a)])];}
 }
 return {groups:m.size,hist,max,best,maxSpan,exSpan};
}

function canon(A) {
 const n=A.length;
 const z=Array.from({length:n},(_,i)=>i).sort((i,j)=>A[i].reduce((a,b)=>a+b,0)-A[j].reduce((a,b)=>a+b,0));
 const sc=A.map(v=>v.reduce((a,b)=>a+b,0));
 const groups=[];for(let i of z){if(!groups.length||sc[i]!==sc[groups.at(-1)[0]])groups.push([i]);else groups.at(-1).push(i)}
 let min=Infinity, p=[];
 function go(g){
 if(g===groups.length){let x=0,c=1;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){if(A[p[j]][p[i]])x+=c;c*=2;}if(x<min)min=x;return;}
 let a=groups[g]; function perm(s){if(s===a.length){p.push(...a);go(g+1);p.length-=a.length;return;}for(let j=s;j<a.length;j++){[a[s],a[j]]=[a[j],a[s]];perm(s+1);[a[s],a[j]]=[a[j],a[s]];}}perm(0);}
 go(0);return min;
}
function expand(n,reps){
 const next=new Set();
 for(let b of reps){const {A}=oldData(n,b);for(let i=0;i<n;i++)A[i].push(0);A.push(Array(n+1).fill(0));for(let a=0;a<(1<<n);a++){for(let i=0;i<n;i++){A[i][n]=a>>i&1;A[n][i]=1-A[i][n]}next.add(canon(A));}}
 return [...next];
}
function left(x){let [i,o,w,e,s,p]=x;return [o,i,w,s,e,p];}
function R(x,z){let [i,o,w,e,s,p]=x;return z? [[2*i-p,o+w,2*w,p,s,p],i-e]:[[2*i,o,2*w,0,s,p],0];}
function steps(k){let a=k.split(',').map(Number);return [R(a,0),R(a,1),R(left(a),0),R(left(a),1)].map(([v,h],j)=>[j>1?left(v).join(','):v.join(','),h,j]);}
function extendsSet(source,target){
 let pred=new Map();for(let [k,l] of source.best)for(let [u,x,j] of steps(k))pred.set(u+":"+ (l[0][0]+x),[k,j]);
 return target.best.map(([k,l])=>[l[0][0],k,pred.get(k+":"+l[0][0])??null]);
}
const reps=require('fs').readFileSync('reps.txt','utf8').trim().split(/\s+/).map(Number);
if(reps.length!==456)throw Error('reps');
const q=sweep(7,reps), rs=expand(7,reps);
if(rs.length!==6880)throw Error('class count');
const B=new Map();for(let x of rs){let p=oldData(8,x).p;if(!B.has(p))B.set(p,[]);B.get(p).push(x);}
let r={groups:0,hist:{},max:0,best:[],maxSpan:0};
for(let list of B.values()){
 const a=sweep(8,list);r.groups+=a.groups;
 for(let [k,v] of Object.entries(a.hist))r.hist[k]=(r.hist[k]||0)+v;
 if(a.max>=r.max){if(a.max>r.max){r.max=a.max;r.best=[];}r.best.push(...a.best);}
 if(a.maxSpan>r.maxSpan){r.maxSpan=a.maxSpan;r.exSpan=a.exSpan;}
}
const seeds={best:[['303,174,432,15,30,45',[[135],[137],[139]]],
 ['174,303,432,30,15,45',[[135],[137],[139]]]]};
if(extendsSet(seeds,q).some(x=>!x[2])||extendsSet(q,r).some(x=>!x[2]))throw Error('innovation');
console.log(q.groups,q.hist,q.maxSpan,r.groups,r.hist,r.maxSpan,r.exSpan);
```

The small-core obstruction here is specific to growing identical-carry windows. It complements [sparsity of the positive quotient-steering macros](https://github.com/eliottcassidy2000/math/blob/909dbb6dabf0840b08a8881d7fff324d12ff40cd/research/weil-chan-pak-positive-macro-tower-height-sparsity.md), a separate construction. A wider operation can change the carry or permit more distinguished vertices; these data do not bound the full Chan–Pak spectrum.
