# Sporadic binary walls retire a Gilbreath corridor

**Theorem.** There are d interior columns, initially integer-valued in [0,M], M≥2. The trace b of their right boundary is certified binary, and the interior evolves by adjacent absolute differences. If every g consecutive times contains a wall 1, the whole corridor becomes binary by time **T=(M−1)(d+g−1)**. This extends [Gauss’s constant-wall result](https://github.com/eliottcassidy2000/math/commit/5b170ee0cf7863d5eb301cf04ea44e3dbb92b305). No assumption about the supply of certified walls in the prime array is made.

**One pulse lowers the cap.** Suppose the current cap is h≥2 and the boundary is 1 at time u. A column at distance j is below h at time u+j: its top interval ends in the wall pulse. The max-apex lemma says that attaining h from a word in [0,h] requires every input to be 0 or h. To prove the lemma, an h output requires parents 0 and h, and every neighboring output in {0,h} propagates the same restriction one step further along the row. Induct upwards from the apex. At distance j, after time u+j the new cap persists because the right neighbor has already dropped one tick earlier and absolute differences preserve [0,h−1]. Thus M−1 pulses at least d times apart suffice, with retirement d ticks after the last. Greedy selection under the g condition gives T. Infinitely many wall 1s suffice for eventual retirement at every fixed width without any bound on the gaps. Conversely, a width-one strip starting at r+2 never becomes binary if its wall has only r ones.

**Sharpness.** Write k=d−1 and G=1 for k=0, otherwise G=2^(1+floor(log₂ k))−k. For every g≥G and M≥2 the deadline is sharp. Put L=d+g−1 and let y be the periodic binary impulse at times L−1,2L−1,… . Prescribe the columns from the first neighbor of the leftmost column through the wall as y, Δy,…,Δ^k y, where Δ is forward binary difference. For d=1 the wall is simply y. The binary evolution accepts these columns since Δx_i=x_(i+1) is exactly its recurrence. Lucas’s rule says that the wall has one packet of submask offsets of k backwards from each impulse. Consecutive packets are separated by L−k=g; the first begins at g−1. The largest gap within a packet is G when k>0, since a jump at a set bit 2^v has length 2^v−(k mod 2^v), nondecreasing over the set bits. The packets are disjoint and the boundary obeys the g constraint. Starting the leftmost column at M makes it lose one on each impulse of y, so it first becomes binary at T. Dyadic d has G=1. For other widths G is a sufficient threshold for sharpness, not claimed necessary. At width three and cap four, for example, the constant wall cools by 7, but allowing isolated zeros raises the sharp worst time to 12.

For the prime wedge, [Riemann’s one-cell-per-gap test](https://github.com/eliottcassidy2000/math/blob/966b7bcbced0d18d07113475fffad4b49e6f9f6b/research/gilbreath-opposite-staircase-boundary-complete.md) says where to aim this test; the missing arithmetic input is a supply of sufficiently early binary walls containing enough 1s.

## Verify 100 small cases

```javascript
for(let d=1;d<=5;d++)for(let M=2;M<=5;M++)for(let g=1;g<=5;g++){
  let s=new Set, n=M+1;
  for(let x=0;x<n**d;x++)s.add(x*g);
  let t=0;
  while(s.size){
    const next=new Set;
    for(const code of s){
      let x=Math.floor(code/g), z=code%g, q=[];
      for(let j=0;j<d;j++){q.push(x%n); x=Math.floor(x/n);}
      for(let b=(z===g-1?1:0);b<=1;b++){
        let v=0,p=1,hot=false;
        for(let j=0;j<d;j++){
          const y=Math.abs(q[j]-(j+1<d?q[j+1]:b));
          hot ||= y>=2; v+=p*y; p*=n;
        }
        if(hot)next.add(v*g+(b?0:z+1));
      }
    }
    s=next;t++;
  }
  const T=(M-1)*(d+g-1), G=d===1?1:2**(1+Math.floor(Math.log2(d-1)))-(d-1);
  if(t>T || (g>=G && t!==T))throw new Error([d,M,g,t,T]);
}
```
