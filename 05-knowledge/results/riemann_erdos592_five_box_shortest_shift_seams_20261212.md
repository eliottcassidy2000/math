# Five shared boxes are necessary and sufficient for the symmetric Darby seams

2026-12-12. The [shift-graph budget note](https://github.com/eliottcassidy2000/math/blob/9b94ec0a9450713ba70b02b39705a2324fbe5cc8/05-knowledge/results/riemann_erdos592_shift_graph_exact_word_budget_20261212.md) gives the exact budget for the original seven-batch schedules. The [ordinal lift](https://github.com/eliottcassidy2000/math/blob/cb7ad4bf7ffc8e8e7a044a51265447bc3c187b0a/research/erdos592-darby-interior-palette-ordinal-lift.md) independently shows that every seam occurs on the actual host. Here we optimize across **all** merged abstract words with the stated pair projections, not just that particular schedule.

Let the oriented pairs AB, AC and BC be nine alternating runs, with the first endpoint owning the outer two runs and all three exact interior words; the other four runs and the two outer runs must each contain a box mark. Prescribe AB type E(p,k), and AC and BC both E(q,d), where p>q≥0, d=p−q, k≥1 and E(s,j)=(u^j,u^s t u^s,u^j).

**The shortest possible merged abstract word has length 4p+2k+13.** A contributes at least 2k+2p+3 letters (from AB), B at least 2p+5 (exact interior from BC and four distinct box positions from AB), and C at least five, as follows.

If C had only four box marks, each of the four C runs in *both* projections would have one, and the matching of these marks would be forced by their order. Denote their positions by c1<c2<c3<c4. In the BC projection every B letter strictly between c1 and c4 lies in one of the exact interior runs, so none is marked box. The B triangle letter lies strictly between c2 and c3. In the AC projection there is an ordinary A letter between c1 and c2, and another between c3 and c4, since d>0. These two A letters bound the entire B run containing the B triangle letter in AB. That run has no box, a contradiction. This argument allows extra unmarked C letters, longer outer runs and arbitrary interleaving.

For equality, use the following word, with A_j and B_j ordinary blocks, C one C box, and superscripts b,t denoting the other marks:

```
A^b B^b A_k B^b
C B_d A_d C A_q A^t A_q C A_d B_q B^t B_q C B_d C
B^b A_k B^b A^b
```

In AB the B run interrupted by the last three C blocks contains the penultimate B box. In AC the two final C letters merge, and in BC the second and third C letters merge. That leaves four C runs in each projection, with different seams. All lengths and marks now attain the lower bound.

## Exact effect on the palette threshold

Within this symmetric three-read family the shift budget is now M=floor((L−13)/2): the seam (q,p)~(p,r) is realizable exactly when 2(p+r)+13≤L. The preceding shift graph proof applies with that M, so the first budget defeating b≥1 colors is **2^(b+2)+11**, not 2^(b+2)+13 (the old number for the fixed seven-box schedules). The pentagon first fits at **27** letters. This also shows why the triangle's repeated short pair type cannot simply be counted as one positional constraint: AC and BC jointly demand a fifth shared box.

The five-batch skeleton lifts by the same finite-countdown padding argument as the seven-batch skeleton. Prepare A at its first box batch, B at its second; their runs of ordinary labels on either side of the respective triangle positions are still k+p and p. Complete them at their designated ending box batches. Complete one ω² block at each of C's five successive batches, absorbing unused blocks into the last. Each projection retains its runs, because all padding is in an existing same-letter batch outside that endpoint's exact itinerary. The abstract minimum is **not** a minimum for ordinal coordinate words with padding.

## Replay of the abstract search

Each nine-run language has a finite deterministic machine: the outer and box runs just remember whether they contain a box; the three exact runs remember the next required tag. The product omits the third letter in each projection. Unit-weight BFS gives the shortest merged word. In the ranges below all 168 instances agree with the proof.

```js
function machine(a,b,s,k){
  const U=n=>"u".repeat(n);
  const req=[null,null,U(k),null,U(s)+"t"+U(s),null,U(k),null,null];
  const char=[a,b,a,b,a,b,a,b,a], states=[[-1,0]];
  const idx=[];
  for(let i=0;i<9;i++){
    idx.push(states.length);
    for(let j=0;j<=(req[i]?.length??1);j++)states.push([i,j]);
  }
  const done=(i,j)=>i<0||j===(req[i]?.length??1),to=[];
  for(const [i,j] of states){
    to.push(Array.from({length:9},(_,c)=>{
      const x=Math.floor(c/3),y="but"[c%3];
      if(x!==a&&x!==b)return i<0?0:idx[i]+j;
      let h=i,l=j;
      if(i<0||x!==char[i]){
        if(i===8||!done(i,j)||char[i+1]!==x)return -1;
        h++;l=0;
      }
      const r=req[h];
      if(r==null)return idx[h]+(l||+(y==="b"));
      return r[l]===y?idx[h]+l+1:-1;
    }));
  }
  return [to,idx[8]+1];
}
function shortest(p,q,k){
  const [A,a]=machine(0,1,p,k),[B,b]=machine(0,2,q,p-q),[C,c]=machine(1,2,q,p-q);
  const m=B.length,n=C.length,g=m*n, dst=g*a+n*b+c,Q=[0],back=new Map([[0,[-1,-1]]]);
  for(let i=0;i<Q.length;i++){
    const v=Q[i];
    if(v===dst){
      let u=v, w=[];
      while(u){let [v,j]=back.get(u);w.push("ABC"[Math.floor(j/3)]+"but"[j%3]);u=v;}
      return [w.length,w.reverse().join(" "),Q.length];
    }
    const u=A[Math.floor(v/g)],y=B[Math.floor(v/n)%m],z=C[v%n];
    for(let j=0;j<9;j++){
      if(u[j]<0||y[j]<0||z[j]<0)continue;
      const w=g*u[j]+n*y[j]+z[j];
      if(!back.has(w)){back.set(w,[v,j]);Q.push(w);}
    }
  }
}
let checked=0;
for(let p=1;p<=7;p++)for(let q=0;q<p;q++)for(let k=1;k<=6;k++){
  if(shortest(p,q,k)[0]!==4*p+2*k+13)throw Error([p,q,k]);
  checked++;
}
console.log(checked);
```
