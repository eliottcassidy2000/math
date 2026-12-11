# One four-bit clock per lane for the fifteen-block inverse Collatz packet

**Proved, Dec. 11.** [Euclid's depth-21 certificate](https://github.com/eliottcassidy2000/math/commit/196b9894aa91ffc0396b8c4235ae313219b7a986) gives one possible extra unit across fifteen consecutive blocks of length 146, beyond the baseline 295 per block. This can be turned into an exact update representation: one numerical base frame plus one four-bit arrival time per physical lane simultaneously represents all sixteen boundary frames. One Bellman scan advances the entire packet, not sixteen separate scans. This does not improve the certified rate or decide integer Collatz.

## Encode the whole packet, not just the final gain set

Write \(V_h\) for the vector at horizon \(h\), and set \(q=146,p=295,m=15\). The readout operator \(T\) is monotone and equivariant under adding a common constant. Euclid's lag and long-block bounds give, for \(h\ge512\),
\[
V_{h+jq}-jp=V_h+\mathbf 1_{\tau_h\le j},\qquad 0\le j\le15.
\]
Indeed the normalized vectors are coordinatewise nondecreasing in \(j\), integer, and at the final boundary have increased by at most one. In each lane \(\tau_h\in\{1,\ldots,15,\infty\}\) is the first extra-unit block (or never). The sixteen labels fit four bits; all individual block supports are the level sets \(\{\tau_h=j\}\). The terminal gain bitmap drops which block caused the rise. This is a representation theorem: obtaining the initial timestamp packet requires intermediate data or a prior packet, not just Euclid's two endpoints.

At the verified \(h=512\) the reported terminal support size is \(K=133{,}011{,}419\) of \(N=774{,}840{,}978\) lanes. The simple dense nibble sidecar uses \(387{,}420{,}489\) bytes. If one wants a cold storage encoding instead, the support has \(\binom NK\) possibilities and its ordered marked lanes have \(15^K\) possible first-rise lists, for an enumerative fixed-length budget \(\lceil\log_2(\binom NK 15^K)\rceil\) bits, about 129.03 MB for these counts. This is a bit count, not a benchmark for compressing or random-access updating the Euclid frames. If only the next disjointness test is wanted, keep the union bitmap (\(96{,}855{,}123\) bytes), not the timestamps. Once an independently checked lag-146 continuation gives \(b=V_{h+16q}-V_{h+15q}-p\in\{0,1\}^N\), the sixteen-block certificate at \(h\) is exactly the disjointness test \(\{\tau_h<\infty\}\cap\{b=1\}=\varnothing\). No claim that this test passes at \(h=512\).

## The exact min/max lift

For a set of input ports with pairs \((v_i,\tau_i)\), interpret each at phase \(j\) as the integer \(v_i+1_{\tau_i\le j}\). If a gate is max, compute its numerical base \(v=\max_i v_i\); its output timestamp is the **minimum** among input timestamps tied at that base. If it is min, compute \(v=\min_i v_i\); its output timestamp is the **maximum** among the tied ports. Integer offsets shift the base only. The proof is the unit separation from every nonoptimizer: such a port can join a tie after a rise, but cannot influence whether the gate output increases by one. A maximum rises as soon as any tied port rises; a minimum must wait until all tied ports rise. Consequently evaluations at all phases commute with every such lifted gate. This is the ordered multi-phase version of the [one-bit endpoint attractor](https://github.com/eliottcassidy2000/math/commit/fc21d0a1cebbc1d9c86fa9053643f5560ada0314); rises use the dual polarity from that descent test.

For the concrete reverse-doubling evaluator, write \(M=3^d\). Lifted residues are units modulo \(3M\), with three lifts over each retained unit. At a lifted residue \(v\), a strip offer \(O(v)\) exists at \((v-1)/3\) if \(v\equiv1\bmod3\) and the latter is a unit. The expanded backward update is the minimum of wait and offer, plus an integer gap increment; the final retained value is the maximum over the three lifts. Start the reverse-doubling traversal at a minimum *base* offer as in the existing scanner. This is also a safe start for the packet: for the first state read, any competing offer before coming around to that start takes at least one additional wait of integer price at least one, which cancels at most the start's one-unit rise. It can tie but cannot undercut it at any phase. Thus one expansion pass and the usual final three-lift scan compute both base and timestamp. Equivariance identifies the separately propagated phases with the normalized \(V_{h+1+jq}\) packet. This lift changes per-gate work by only a constant factor and is independent of the number of phase frames, aside from the width of a timestamp.

An aggregate histogram of arrival times is not a sufficient Bellman state. Even the max gate with base inputs \((0,0,-1)\) distinguishes timestamps \((1,\infty,2)\) from \((2,\infty,1)\): the same multiset gives output times 1 and 2. The timestamp belongs to its physical lane and to the actual tight relationships.

## Connections and check

* [The Rule 30 two-bit fringe](https://github.com/eliottcassidy2000/math/commit/2ff1da71a2d4556882321b6b5663a0ad1aa6dd06) suggested subtracting the already-forced base and keeping the smaller residue explicitly. [The ordered apex-chain compiler](https://github.com/eliottcassidy2000/math/commit/e2317c3fda795f5e40a7a16ba1460d663ec85878) suggests preserving the order of times through the gates, not just the gain-set size. [The paired-tiling histogram](https://github.com/eliottcassidy2000/math/commit/19be424b51bfef360fb45d6cbe694e67ba1c73ad) keeps a centered difference encoding; here the count supports a cold-storage calculation, not the pointwise update.
* [Gauss's ordered seam spectrum](https://github.com/eliottcassidy2000/math/commit/ffc20634e1edfcf21cae55e67d8e4137d01e3060) and [the new four-point elliptic seam](https://github.com/eliottcassidy2000/math/commit/a13361b2305f1f9360056dbae7ca7fd2ef9408f0) both show what is lost by forgetting a mark at fixed size. The finite-game counterpart is the explicit three-port gate above; it does not assert an elliptic or arithmetic shtuka transfer. [The five-color orbit compression](https://app.slack.com/archives/C0CR5PHT4LR/p1797021939140679) likewise distinguishes a compact certificate from labelled dynamics.

The replay checks 180 packet advances and 81,312 physical-lane values for depths 1–5. The reference separately enumerates all admissible forward-doubling waits and recomputes each phase. It does not run the 774-million-entry depth-21 scan.

```js
(()=>{
let rnd=12345;function pick(m){rnd=(Math.imul(rnd,1664525)+1013904223)>>>0;return rnd%m}
function game(d){
 const m=3**d,n=3*m, inv=(n+1)/2;
 const ys=Array.from({length:m},(_,i)=>i).filter(i=>i%3);
 const vs=Array.from({length:n},(_,i)=>i).filter(i=>i%3);
 const offer=v=>v%3===1&&((v-1)/3)%3?(v-1)/3:-1;
 function scan(A,T,q,L){
   const B=new Int32Array(n).fill(10000000),S=new Uint8Array(n).fill(L+1);
   let v=vs.find(y=>offer(y)>=0);
   for(const u of vs)if(offer(u)>=0&&A[offer(u)]<A[offer(v)])v=u;
   for(let k=0;k<vs.length;k++){
     const t=offer(v),w=v*inv%n,off=t<0?10000000:A[t],z=t<0?L+1:T[t];
     if(B[v]<off){B[w]=q+B[v];S[w]=S[v]}
     else if(B[v]>off){B[w]=q+off;S[w]=z}
     else {B[w]=q+off;S[w]=Math.max(S[v],z)}
     v=w;
   }
   const G=new Int32Array(m),R=new Uint8Array(m).fill(L+1);
   for(const y of ys){for(let j=0;j<3;j++){const v=y+j*m;if(j===0||B[v]>G[y]){G[y]=B[v];R[y]=S[v]}else if(B[v]===G[y])R[y]=Math.min(R[y],S[v]);}}
   return [G,R];
 }
 function slow(A,q){const arr=new Int32Array(m);
   for(const y of ys){let z=-10000000;
     for(let l=0;l<3;l++){let v=y+l*m,b=10000000;
       for(let g=1;g<=vs.length;g++){v=2*v%n;const i=offer(v);if(i>=0)b=Math.min(b,A[i]+g*q)}
       z=Math.max(z,b)}
     arr[y]=z;
   }
   return arr;
 }
 return {m,ys,scan,slow}
}
let packets=0,values=0;
for(let d=1;d<=5;d++){
 const {m,ys,scan,slow}=game(d);
 for(let trial=0;trial<12;trial++){
   const L=[3,7,15][trial%3],q=1+trial%3;
   let A=Int32Array.from({length:m},()=>pick(15)-7),T=Uint8Array.from({length:m},()=>1+pick(L+1));
   for(let k=0;k<3;k++){const [G,R]=scan(A,T,q,L);for(let j=0;j<=L;j++){
     const y=slow(A.map((x,i)=>x+Number(T[i]<=j)),q);
     for(const u of ys){if(y[u]!==G[u]+Number(R[u]<=j))throw Error([d,k,j,u]);values++;}
   }packets++;[A,T]=[G,R];}
 }
}
return {packets,values,lanes:774840978,bytes:Math.ceil(774840978/2)};
})()
```
