# Actual-prime parity-run bounds under a local gap cap

Unlike a sparse-wheel deletion model, the following bounds apply to **actual consecutive primes** whenever their input cone obeys the stated cap. Use half-gaps as fold zero. For a run of length L at fold t, all L+t supporting half-gaps must lie in [1,G], and the underlying primes must exceed the largest wheel prime. The wheel test below is sharp in its residue-walk model, not asserted sharp for prime realizations.

| Fold t | G=3, wheel 7#: even / odd | G=5, wheel 7#: even / odd | G=5, wheel 13#: even / odd | G=7, wheel 13#: even / odd |
|---:|---:|---:|---:|---:|
| 0 | 1 / 7 | 5 / 29 | 5 / 29 | 18 / 118 |
| 1 | 6 / 4 | 28 / 30 | 28 / 19 | 117 / 97 |
| 2 | 5 / 2 | 29 / 8 | 27 / 8 | 116 / 45 |
| 3 | 4 / 7 | 28 / 30 | 26 / 30 | 115 / 156 |
| 4 | 6 / 2 | 29 / 30 | 29 / 17 | 155 / 155 |
| 5 | 5 / 8 | 29 / 28 | 28 / 22 | 154 / 124 |
| 6 | 7 / 6 | 28 / 28 | 27 / 22 | 153 / 192 |

For G=5, for example, a first-fold all-odd run of length 20 or more is **impossible** in actual prime gaps above 13 if every supporting full gap is ≤10. Longer runs can include wider supporting gaps; there is no location-free bound with the cap removed.

As an independent reality check, a sieve through 10,000,000 for primes ≥17 gives maxima 13 even and 8 odd at G=5,t=1, ending at primes 4289 and 55843 respectively. For G=3 its seven odd fold-zero half-gaps ending at 344269 attain the wheel ceiling. These are finite lower examples, not universal maxima.

## Finite memory and correct initialization

In residues modulo the odd wheel divide prime values by 2; a half-gap is then exactly the increment on the wheel. The parity at fold t is the XOR of the half-gap bits selected by row t of Pascal. Given the previous t half-gap bits, a run of prescribed parity uniquely specifies the next bit, since the newest coefficient is one. A state stores this t-bit memory and the current unit residue. Initialize by taking t genuinely allowed half-gap steps, then put a directed edge for each next gap of the mandated parity ≤G which lands on a unit. Restrict to states reachable after initialization, remove the source states in topological order, and take the longest path. Every listed frontier is acyclic. At t=0 the memory is empty. The compatible origin is never chosen separately for the different output sites.

This uses the [actual-prime repeated-tail obstruction](https://github.com/eliottcassidy2000/math/blob/9f0f4d87edd39b9630d27fbea21f72181a112d46/research/gilbreath-pascal-plateau-inverse-prime-gap-primorial-fence.md) and the [parity programming dictionary](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath_worst_mean_parity_wheel_20261214.md), but constrains the *whole run at one folding depth*, not arbitrary editable parity programs.

## An all-depth analytic bound at cap three

Let P be the least power of two ≥t+1. The prescribed parity run determines the input bits by a reversible order-t recurrence (or a constant if t=0). Extend this recurrence indefinitely. Since (1+S)^(t+1) kills the bit sequence, (1+S)^P=1+S^P does as well. The actual finite bit tape agrees with a P-periodic one. Write O for its number of ones per P.

With G=3, an even half-gap must be 2. Modulo 3, this moves 2→1; between successive even gaps there must be **exactly one** gap 1, moving back 1→2, and all other gaps in between must equal 3. If the tape has no even gap, it has at most a single 1; mod 5 each constant-3 stretch has at most three gaps, so the tape has length at most seven. If it has no odd gap, it has at most one gap by mod 3.

In the mixed case with at least P gaps, mark one even-gap phase, first occurring at index s<P. Between two consecutive copies of that phase, all E=P−O even gaps get paired with their respective single 1s, and the remaining O−E gaps equal 3. The displacement in half-coordinate is therefore **3O**, regardless of which slots supplied the 1s. For any prime q>3 with q∤O and with the underlying primes >q, those phase starts cannot fill q residues. If the input tape has n gaps, this gives floor((n−1−s)/P)≤q−2, hence n≤qP−1. The global run length is at most qP−1−t whenever that case applies; tapes shorter than P or with no even or odd gap are treated as above.

At **fold 39**, P=64 and O is even: (1+S)^63 is the sum of all 64 phases and annihilates a bit sequence whose 39th fold is constant. In the mixed case at least one of 5 and 7 fails to divide O, since a positive even common multiple would be ≥70. Thus the bound for actual primes >7 is **L≤408** whenever the entire input cone has full gaps ≤6. It avoids any enormous parity-state census, but does not claim a useful cap when prime gaps grow with location.

## Wheel replay
```js
function test(ps,G,t,b){
 const P=ps.reduce((a,b)=>a*b,1),M=1<<t,len=P*M;
 const ok=new Uint8Array(P);for(let x=0;x<P;x++)if(ps.every(p=>x%p))ok[x]=1;
 let need=new Uint8Array(M),pm=Uint8Array.from({length:M},(_,x)=>x.toString(2).replace(/0/g,"").length%2),q=0;
 for(let k=0;k<t;k++)if((k&t)===k)q|=1<<(t-1-k);
 for(let m=0;m<M;m++)need[m]=b^pm[q&m];
 let cur=new Uint8Array(len);for(let x=0;x<P;x++)if(ok[x])cur[x*M]=1;
 for(let j=0;j<t;j++){let nxt=new Uint8Array(len);for(let s=0;s<len;s++)if(cur[s]){let x=Math.floor(s/M),m=s%M;for(let g=1;g<=G;g++){let y=(x+g)%P;if(ok[y])nxt[y*M+(((m<<1)|(g&1))&(M-1))]=1;}}cur=nxt;}
 function edges(s,f){let x=Math.floor(s/M),m=s%M;for(let g=need[m]||2;g<=G;g+=2){const y=(x+g)%P;if(ok[y])f(y*M+(((m<<1)|(g&1))&(M-1)));}}
 let active=[],seen=cur.slice();for(let s=0;s<len;s++)if(cur[s])active.push(s);
 for(let i=0;i<active.length;i++)edges(active[i],v=>{if(!seen[v]){seen[v]=1;active.push(v);}});
 let ind=new Uint8Array(len);for(let x of active)edges(x,v=>ind[v]++);
 let Q=active.filter(x=>!ind[x]),dist=new Int32Array(len).fill(-1),max=0;
 for(let x of active)if(cur[x])dist[x]=0;
 for(let i=0;i<Q.length;i++){let x=Q[i];edges(x,v=>{if(dist[x]>=0){dist[v]=Math.max(dist[v],dist[x]+1);max=Math.max(max,dist[v]);}if(--ind[v]===0)Q.push(v);});} 
 return Q.length===active.length ? max : null;
}
const rows=[[3,5,7],[3,5,7,11,13]].flatMap((p,i)=>
 (i===0?[3,5]:[5,7]).map(G=>Array.from({length:7},(_,t)=>[test(p,G,t,0),test(p,G,t,1)])));
if(JSON.stringify(rows)!=="[[[1,7],[6,4],[5,2],[4,7],[6,2],[5,8],[7,6]],[[5,29],[28,30],[29,8],[28,30],[29,30],[29,28],[28,28]],[[5,29],[28,19],[27,8],[26,30],[29,17],[28,22],[27,22]],[[18,118],[117,97],[116,45],[115,156],[155,155],[154,124],[153,192]]]")throw Error(rows);
```
