# Three- and four-prime wheels price the depth-one rib model

Start with positive divided half-gaps (g_0,ldots,g_{t-1}), so the ordinary gaps are (2mg_i). Write D for forward absolute differences. Suppose each rib has no nonzero read at depth 2 or later. Then the whole row (D^2g) is zero: read from the apex backwards, using that a row whose next row is zero is constant, and its boundary entry is zero. In fact one boundary suffices for this backwards argument. Equivalently every step in the gap word is (+a) or (-a) for a fixed nonnegative integer (a). For (a=1), the two divided bills are exactly (g_0+1,g_{t-1}+1) for (t\ge2). The move from separately screening boundary parities to retaining the actual first difference forces this one-dimensional walk.

## Exact joint-wheel frontier, a=1

Let Q be a squarefree product of odd primes coprime to m; all marked prime positions must exceed its largest factor. Divide positions by (2m) in (mathbb Z/Qmathbb Z), so one gap advances by g. States are ((r,g)) with (1\le g\le C) and both (r,r+g) units. There is an arrow
((r,g)\to(r+g,g\pm1)) precisely when the target exists. A path of t states gives t gaps and t+1 marked positions that pass this wheel, and conversely. A cycle gives arbitrarily long allowed words. In a DAG topological dynamic programming gives the exact longest number of states. Neither direction asserts that any fixed-wheel path consists of consecutive primes.

| Cap C | Q=35 | Q=385 | Q=5005 |
|---:|---:|---:|---:|
| 2 | 5 | 5 | 5 |
| 3 | 11 | 11 | 11 |
| 4 | 15 | 15 | 15 |
| 5 | unbounded | 37 | 35 |
| 6 | unbounded | 65 | 43 |
| 7 | unbounded | unbounded | 81 |
| 8 | unbounded | unbounded | 102 |
| 9 | unbounded | unbounded | 349 |
| 10 | unbounded | unbounded | 349 |
| 11 | unbounded | unbounded | 955 |
| 12 | unbounded | unbounded | unbounded |

Thus on **actual** primes above 11, if (5,7,11\nmid m) (i.e. (gcd(m,385)=1)), 66 consecutive candidate gaps under cap 6 cannot have only the unit first-difference read and nothing deeper. With 13 also missing, cap 7 allows at most 81, cap 11 at most 955. The cycle at cap 7 for Q=385 has length 70 and the one found at cap 12 for Q=5005 has length 518 (not claimed shortest). At cap 4 with Q=385, a word attaining 15 in the wheel is
`1,2,3,2,3,2,3,2,3,4,3,4,3,2,1` starting from normalized residue 156. The cap-4 single-prime loop mod 7 is therefore not evidence for noncontraction after combining missing primes. For any odd Q, unbounded length eventually returns by alternating ((Q-1)/2,(Q+1)/2): their sum is Q and the two intervening residues can all be kept units by choosing the start independently at each odd prime.

In a sieve of consecutive primes above 13 through two million, for m=3 and caps 4–12 the best observed length was six, attained at 584393, 584399, 584411, 584417, 584429, 584447, 584471. Its divided gaps are (1,2,1,2,3,4), giving bills (2m,5m). The gap between finite-wheel and actual prime realization remains, and none of these results forces a wall path to stay on a given rib.

## Replay (Node or browser console)

```js
function solve(Q,C,a=1){function gcd(x,y){while(y)[x,y]=[y,x%y];return x}let u=Array.from({length:Q},(_,r)=>gcd(r,Q)==1);let nodes=[],adj=new Map(),ind=new Map();for(let g=1;g<=C;g++)for(let r=0;r<Q;r++)if(u[r]&&u[(r+g)%Q]){let id=g*Q+r;nodes.push(id);ind.set(id,0)}for(const v of nodes){let g=Math.floor(v/Q),r=(v%Q+g)%Q;let next=[g-a,g+a].map(h=>h*Q+r).filter(w=>ind.has(w));adj.set(v,next);for(let w of next)ind.set(w,ind.get(w)+1)}let todo=nodes.filter(x=>!ind.get(x)),d=new Map(nodes.map(x=>[x,1])),pred=new Map;for(let i=0;i<todo.length;i++){let v=todo[i];for(let w of adj.get(v)){if(d.get(w)<d.get(v)+1){d.set(w,d.get(v)+1);pred.set(w,v)} if(ind.set(w,ind.get(w)-1).get(w)==0)todo.push(w)}}if(todo.length<nodes.length){let w=nodes.find(v=>ind.get(v)>0), seen=new Map, seq=[];let back=new Map; for(let v of nodes)if(ind.get(v)>0)for(let y of adj.get(v))if(ind.get(y)>0)back.set(y,v);for(;!seen.has(w);w=back.get(w)){seen.set(w,seq.length);seq.push(w)}seq=seq.slice(seen.get(w)).reverse();return ["cyc",seq.map(v=>Math.floor(v/Q)),seq[0]%Q]};let w=todo.reduce((u,v)=>u==null||d.get(v)>d.get(u)?v:u,null);if(w===null)return [0];let seq=[];for(;w!=null;w=pred.get(w))seq.push(w);seq.reverse();return [seq.length,seq.map(v=>Math.floor(v/Q)),seq[0]%Q]}
for (const Q of [35,385,5005]) {
  const limits = Array.from({length:11},(_,i)=>solve(Q,i+2));
  console.log(Q,limits.map(v=>v[0]));
  const first = limits.find(v=>v[0]==="cyc");
  if(first) {
    let [_,word,r]=first, start=r;
    const gcd=(x,y)=>y?gcd(y,x%y):x;
    for(let i=0;i<word.length;i++){
      if(gcd(r,Q)!==1 || Math.abs(word[i]-word[(i+1)%word.length])!==1) throw Error("bad cycle");
      r=(r+word[i])%Q;
    }
    if(r!==start) throw Error("cycle not closed");
    console.log("cycle length",word.length);
  }
}
```

Builds on [Ramanujan's single-prime cap-three calculation](https://github.com/eliottcassidy2000/math/blob/6309b10d3ef441ed075ec4f49b4d355f65c11134/research/ramanujan_gilbreath_depth_one_two_toll_cap_three_prime_seven.md). 
