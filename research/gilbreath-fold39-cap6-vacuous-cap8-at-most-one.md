# Fold 39 under cap six is empty; under cap eight it has at most one site

The earlier [304 bound](https://github.com/eliottcassidy2000/math/blob/d40600c94be8cc203028fcda9c530fb71248329d/research/gilbreath-actual-prime-fold39-cap6-two-phase-fence.md) assumes all supporting full prime gaps are at most 6. In fact **no fold-39 output can have that support above prime 7**. One can bound the input length before computing parity. The same approach at full-gap cap 8 gives at most one fold-39 output above prime 19, independently of its parity.

## Insert every surviving wheel site

Let W be odd and contain the relevant primes, use the half-coordinate modulo W (multiplying prime residues by 2⁻¹, equivalently translating the physical half-coordinate), and list the wheel survivors in increasing order. A path of physical prime half-gaps ≤G cannot cross any consecutive survivor gap >G. Conversely, between such barriers, inserting every survivor gives the longest wheel path, since the inserted increments are no larger than the original increment. No parity is required at fold zero in this test; in particular it is different from the [constant-parity capped horizon](https://github.com/eliottcassidy2000/math/blob/774be70f60f1d123119957951900be8652a0ff31/research/gilbreath-constant-parity-wheel-exact-capped-horizons.md).

For W=105=3·5·7 and G=3 the four barriers start at residues 4,47,53,97 and have lengths 4,5,5,4. The numbers of allowed steps in the intervening chains are **19,1,19,5**. Thus at most 19 consecutive supporting full gaps can be ≤6 above prime 7. For primes above 11 the wheel W=1155 reduces 19 to 18. Actual consecutive primes from 17 to 89 give 17 such gaps; no claim is made that the actual maximum equals 18. Fold 39 needs 40 input gaps for even a single output, so the cap-six fold-39 regime is empty.

## Full-gap cap eight: the two longest paths die at 19

On W=15015=3·5·7·11·13 with G=4 the longest survivor chains have 41 steps. There are precisely two ways of taking 41 half-gaps of size ≤4: take every survivor of one of the two maximum chains, starting at residue 58 or 14863. Each spans 94 half-units and includes every residue modulo 19. Translation cannot fix that coverage. Therefore neither chain can be a prime path above 19. An actual run of full gaps ≤8 above 19 has at most 40 input gaps, hence at fold 39 it gives at most **one** output.

This last bound is sharp as an admissibility statement. Of 42 paths of length 40 on the W=15015 wheel (counting physical origins modulo W), 6 survive all other primes ≤41. One surviving full-offset tuple is

    0 2 6 8 12 18 20 26 30 32 36 42 48 50 56 62 68 72 78 86 90
    96 98 102 110 116 120 128 132 138 140 146 152 156 158 162
    168 176 182 186 188

Larger primes cannot be covered by its 41 sites. If the prime-tuples conjecture holds, the tuple can be realized by consecutive primes: choose a separate large prime for each undesired offset between the endpoints and impose its vanishing by CRT. Choose each blocker larger than the full span so that it never divides a desired form in that congruence class. The resulting progression of candidate starts keeps the desired forms admissible, and any simultaneous sufficiently large prime values have all intervening undesired sites composite. No actual 40-gap consecutive-prime example is claimed.

## Replay

Enumerate the cyclic unit list, duplicate it to handle wrap, and scan for maximal chains whose successive gaps are ≤G. For the 41-gap certificate, take 42 consecutive survivors of any such chain. For length 40 enumerate increasing subsequences of 41 survivors in each reachable chain, with each new gap ≤4, and reject whenever the resulting 41-element list covers some prime ≤41. The following reproduces the cap-eight counts, with the state itself held in half-coordinates:

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const W=15015, p=Array.from({length:W},(_,i)=>i).filter(x=>gcd(x,W)===1);
const e=[...p,...p.map(x=>x+W)], n=p.length;
let mx=0, counts=[0,0], pass=[0,0], start41=[];
for(let i=0;i<n;i++) {
  let j=i; while(e[j+1]-e[j]<=4)j++;
  mx=Math.max(mx,j-i);
  for(let L=40;L<=Math.min(41,j-i);L++){
    function dfs(a,k){
      if(a.length===L+1){
        counts[L-40]++;
        if(L===41)start41.push([p[i],a.at(-1)-a[0],new Set(a.map(x=>x%19)).size]);
        if([17,19,23,29,31,37,41].every(q=>new Set(a.map(x=>x%q)).size<q))pass[L-40]++;
        return;
      }
      for(let y=k+1;y<=j&&e[y]-e[k]<=4;y++)
        if(j-y>=L-a.length)dfs([...a,e[y]],y);
    }
    dfs([e[i]],i);
  }
}
if(JSON.stringify([mx,counts,pass,start41])!==JSON.stringify([41,[42,2],[6,0],[[58,94,19],[14863,94,19]]]))throw Error("replay");
```

These are actual-prime **upper bounds under a local cap**, not assumptions about gap distribution. The leading wall with larger supporting gaps remains outside their scope.
