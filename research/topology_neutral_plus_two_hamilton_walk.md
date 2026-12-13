# A +2 Hamilton-path repair inside a single robust topology type

Hadamard's [reachability-changing +2 boundary](https://github.com/eliottcassidy2000/math/blob/de0e72fffc4f73af590ee45a30a23bdf965bebb2/research/tournament_topology_plus_two_boundary_20261213.md) directs larger repairs to the inside of strong components. Here is an exact example where both +2 moves are invisible even to the **complete unmarked robust reachability tower**, not merely to its first level.

On six vertices 0,…,5, index unordered pairs (i,j), i<j, in lexicographic order starting at bit 0. Write i→j on bit 1 and j→i on bit 0. Then masks 280, 344, 1368 form a two-edit walk with Hamilton-path counts **41 → 43 → 45**. The first step reverses 3→1 (bit 6), and the second reverses 4→2 (bit 10). The three marked score vectors are (2,2,2,3,3,3), (2,3,2,2,3,3), and (2,3,3,2,2,3). Thus each edit simply swaps which endpoint is high and which is low. All three boards have maximum cyclic-triangle count, and their [entire robust topology towers](robust_tournament_topology_and_complement_line.md) are isomorphic via that same endpoint swap. These are genuine different tournament classes because H differs.

For replay, run the subset recurrence F({v},v)=1 and F(S∪{w},w)+=F(S,v) when v→w and w∉S; the full-set sum gives H. Here is the full short certificate:
```js
for (const z of [280,344,1368]) {
  const n=6, N=1<<n, A=Array(n).fill(0), d=Array(n).fill(0);
  let k=0;
  for(let i=0;i<n;i++) for(let j=i+1;j<n;j++,k++){
    const [u,v] = (z>>k&1) ? [i,j] : [j,i];
    A[u] |= 1<<v; d[u]++;
  }
  const F=Array.from({length:N},()=>Array(n).fill(0));
  for(let v=0;v<n;v++)F[1<<v][v]=1;
  for(let S=1;S<N;S++)for(let v=0;v<n;v++)if(S>>v&1)
    for(let w=0;w<n;w++)if(!(S>>w&1) && (A[v]>>w&1))
      F[S|1<<w][w]+=F[S][v];
  console.log(z,d,F[N-1].reduce((a,b)=>a+b,0));
}
```

This is a finite example, not an all-count realization or an extension to arbitrary prescribed path counts. The usable search restriction is to start with a high-to-low arc in a near-regular even tournament, so the edit is guaranteed topology-neutral up to relabeling before checking the marked Hamilton response.
