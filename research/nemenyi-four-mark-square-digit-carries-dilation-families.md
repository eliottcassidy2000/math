# Four-mark square observers: complete bounded-span census and unbounded dilation families

Let A={0,a,b,d}, 0<a<b<d, and M_A(h)=sum_{j in A}10^(hj). Suppose x and M_A(h)^2 x both eventually have decimal digits only 6 or 7. Write u and v for their late binary deviations from 6.

**Theorem (exact finite certificate).** For all 84 supports A with d<=9 at h=1, x is rational. In the 79 primitive supports (gcd(A)=1), exactly 27 permit nonconstant tails: precisely those with four distinct residues modulo 5. Their tails are all rotations of 00111 and 01011, together with the constant zero tape. The remaining 52 primitive supports have only the constant zero tape. The five nonprimitive supports have recurrent cycle inventories given below.

**Theorem (unbounded h).** For the following fourteen primitive supports and *every* integer h>=1, x is rational. Eight supports admit only the eventual all-6 tape, regardless of h:
- 0,1,4,6
- 0,2,5,6
- 0,2,3,8
- 0,5,6,8
- 0,1,4,9
- 0,3,4,9
- 0,5,6,9
- 0,5,8,9
The other six, listed below, have precisely the following tails: each residue lane modulo h is either all zero, or one of the three phases of 011 repeated, and no two cyclically adjacent lanes are nonzero. Hence period divides 3h and the number of purely periodic marked tapes is trace([[1,3],[1,0]]^h), starting 1,7,10,31,61,154. This is a three-colored independent-set clock, not the five-cycle clock of four equally spaced marks.
- 0,1,2,5
- 0,3,4,5
- 0,1,5,7
- 0,2,3,7
- 0,2,6,7
- 0,4,5,7

Neither theorem assumes a bound on the eventual starting index. They do not show that pi itself escapes 6/7; they show that at least one of pi and any one of the specified multiples does. A generic proof of irrationality is not enough to determine which.

## Exact carry and finite-state proof

M_A(h) is 1 modulo 3, so subtracting the constant 2/3 from both numbers leaves the multiply relation unchanged modulo integers. For q_j=[z^j](sum_{a in A} z^a)^2 and w_i=sum_j q_j u_(i+hj), the exact carry is
c_i=sum_{k>=0}(w_(i+k)-v_(i+k))*10^(-k-1).
The equality modulo integers of the tails makes c_i an integer. Since -1<=w-v<=16, c_i lies in {0,1}. Thus w_i+c_(i+1)=10c_i+v_i. In particular w is in {0,1,9,10,11}, and c_i=1 iff w_i>=9.

At h=1 make a vertex (u_i,...,u_(i+2d-1),c_i). Append a bit and next carry if the equality permits v_i=0 or 1. This is an exact finite directed graph, including real decimal carries rather than an assumed carry-free observer. Trim vertices with no incoming or outgoing edge repeatedly. Every infinite forward path eventually belongs to the trimmed graph: a path cannot visit a trimmed vertex indefinitely, since repeating such a vertex produces a cycle. In the census every remaining vertex has outdegree exactly one, so eventual periodicity follows. The explicit inventory proves completeness, including collisions of opposite-labelled shifts. Conversely any cycle of this graph gives a real periodic binary tail and its legitimate output, by the telescoping carry identity. For a support with four distinct mod-5 residues the explicit periodic certificate is P=J-S^r on a five-cycle, P²=3J+S^(2r), so each binary word of weight 3 gives w=9+its named shift.

For general dilation h, first discard the seam but retain the five allowed values of w. On each h-lane run a binary sliding-window graph of length 2d with edge condition w in {0,1,9,10,11}. For the fourteen listed primitive supports every vertex surviving two-sided trimming has outdegree one. Their full cyclic word inventories are recorded below. The valid adjacent lane pairs are computed by substituting w(t) and c(t)=1[w(t)>=9] into w(t)+c_next(t)-10c(t) in {0,1}, checking one complete common period. At the last lane the next lane is the first lane shifted by one time unit; a shift permutes the cyclic states. In the eight constant-only cases the only edges are from the zero state to every state; nonzero states have no outgoing edge. In the six other cases the same holds for any length-eight extra states; after removing those sinks, zero can go to zero or any phase of 011, while any phase of 011 can go only to zero. The seam has exactly the same condition because the zero/nonzero label is shift-invariant. Any allowed cyclic choice of lane states produces genuine binary output by carry telescoping. This proves the explicit count and period bound, for unbounded h, not merely the checked dilations.

## Replay (JavaScript, no dependencies)

The function returns the full recurrent inventory and checks that no trimmed vertex branches. The two graphs use identical q_j so the distinction is retaining or forgetting c.

```js
function census(A,marked) {
  const d=2*A.at(-1), q=Array(d+1).fill(0);
  for(const a of A) for(const b of A) ++q[a+b];
  const N=2**d, K=(marked?2:1)*N;
  const adj=new Int32Array(4*K).fill(-1), rev=new Int32Array(4*K).fill(-1);
  const indeg=new Uint8Array(K), outdeg=new Uint8Array(K), sums=new Uint8Array(N);
  for(let x=1;x<N;x++){const z=x&-x;sums[x]=sums[x-z]+q[d-1-(31-Math.clz32(z))];}
  function edge(u,v){adj[4*u+outdeg[u]++]=v;rev[4*v+indeg[v]++]=u;}
  for(let x=0;x<N;x++)for(let b=0;b<2;b++){
    const s=sums[x]+b*q[d], y=(2*x+b)%N;
    if(marked) {
      for(let c=0;c<2;c++)for(let n=0;n<2;n++)
        if(s+n-10*c===0||s+n-10*c===1)edge(2*x+c,2*y+n);
    } else if([0,1,9,10,11].includes(s))edge(x,y);
  }
  const queue=[], dead=new Uint8Array(K), kill=u=>{dead[u]=1;queue.push(u)};
  for(let i=0;i<K;i++)if(!indeg[i]||!outdeg[i])kill(i);
  for(let k=0;k<queue.length;k++){
    const u=queue[k];
    for(let j=0;j<4;j++){
      let v=adj[4*u+j];if(v>=0&&!dead[v]&&!--indeg[v])kill(v);
      v=rev[4*u+j];if(v>=0&&!dead[v]&&!--outdeg[v])kill(v);
    }
  }
  const core=K-queue.length, cycles={}, words=[], seen=new Uint8Array(K);
  let branch=0;
  for(let i=0;i<K;i++)if(!dead[i]&&outdeg[i]>1)branch++;
  if(branch)return {core,branch};
  for(let i=0;i<K;i++)if(!dead[i]&&!seen[i]){
    const path=[];let u=i;
    while(!seen[u]){
      seen[u]=1;path.push(u);
      u=Array.from(adj.subarray(4*u,4*u+4)).find(v=>v>=0&&!dead[v]);
    }
    const pos=path.indexOf(u);
    if(pos>=0){
      const C=path.slice(pos), l=C.length;
      cycles[l]=(cycles[l]||0)+1;
      const w=C.map(x=>((marked?x>>1:x)>>(d-1))).join('');
      for(let k=0;k<l;k++)words.push(w.slice(k)+w.slice(0,k));
    }
  }
  return {core,branch,cycles,words,q};
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
const cases=[];
for(let d=3;d<=9;d++)for(let a=1;a<d;a++)for(let b=a+1;b<d;b++){
  const A=[0,a,b,d], r=census(A,true);
  if(r.branch)throw Error('branch '+A);
  if(A.reduce(gcd)===1){
    const target=new Set(A.map(a=>a%5)).size===4?11:1;
    if(r.core!==target)throw Error('wrong core '+A);
    const t=census(A,false);
    if(!t.branch){
      const L=t.words.reduce((l,w)=>l*w.length/gcd(l,w.length),1);
      const V=t.words.map(w=>Array.from({length:L},(_,i)=>t.q.reduce((s,q,j)=>s+q*Number(w[(i+j)%w.length]),0)));
      const B=V.map(w=>V.map(v=>w.every((x,i)=>[0,1].includes(x+Number(v[i]>=9)-10*Number(x>=9)))));
      for(let i=0;i<t.words.length;i++)for(let j=0;j<t.words.length;j++){
        const a=t.words[i],b=t.words[j];
        const expected=a==='0'||(a.length===3&&b==='0');
        if(B[i][j]!==expected)throw Error('seam '+A);
      }
      cases.push([A,t.words]);
    }
  }
}
if(cases.length!==14)throw Error('lane census');
```

Marked nonprimitive supports (cycle length : number of cycles):
- 0,2,4,6: {"1":1,"5":2,"6":1,"10":9}
- 0,2,4,8: {"1":1,"5":2,"6":1,"10":9,"12":1}
- 0,2,6,8: {"1":1,"5":2,"10":9}
- 0,4,6,8: {"1":1,"5":2,"6":1,"10":9,"12":1}
- 0,3,6,9: {"1":1,"5":2,"9":1,"15":66,"45":2}

Relaxed lane inventories (representative count is by rotation; total states include all phases):
- 0,1,2,5: 0, 011
- 0,3,4,5: 0, 011
- 0,1,4,6: 0, 00011111
- 0,2,5,6: 0, 00011111
- 0,1,5,7: 0, 01011011, 011
- 0,2,3,7: 0, 011
- 0,2,6,7: 0, 01011011, 011
- 0,4,5,7: 0, 011
- 0,2,3,8: 0, 00110111011, 01010101111
- 0,5,6,8: 0, 00110111011, 01010101111
- 0,1,4,9: 0, 0001111001111
- 0,3,4,9: 0, 0010111101
- 0,5,6,9: 0, 0010111101
- 0,5,8,9: 0, 0001111001111

## Structural dictionary and scope

The March pair-partition identity (a0d13501ecd348fdfbfeee9677f49de44e20860a) separates disjoint edge witnesses from shared vertices: q counts ordered pairs, and off-diagonal pairs carry weight two. The March determinant/score separation (ed74aa2a562531d99ac74a3d98be79385ed0ba9c) is an example of a coarse projection retaining the count but discarding a more discriminating marked invariant: here the five-value relaxed graph admits dead-end eight-, ten-, eleven- and thirteen-cycles that actual decimal seams kill. The transitive-regular transfer spectrum and position-parity Gram distinction (29352803fd6148320fa97830c41fbb5348e68d76) motivates separating a local transfer operator from its marked cyclic closure; the latter here has trace of a two-state weighted matrix even though the individual lanes have many phases. These comparisons explain specific reusable mechanisms, not a proof transfer from tournament counts to pi.

The appropriate general question is whether every four-mark support gives eventual periodicity under the square observer, even beyond span nine and for any common dilation. A necessary step is to control the coupled seam when the relaxed graph branches; replacing it by the five-symbol palette alone is not valid. The pi-specific implication needed to force a second pure tape is still unknown.
