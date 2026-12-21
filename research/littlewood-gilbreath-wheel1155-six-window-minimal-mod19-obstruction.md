# A minimal six-window prime-wheel obstruction at 19

In the fixed wheel-1155, depth-four, cap-five frame starting at 527 and advancing by physical span 1250, [every cutoff-39 maximizing marked packing](https://github.com/eliottcassidy2000/math/blob/474f823ce0d61b02949310a609fac9deeb68e41b/research/littlewood-gilbreath-wheel1155-compulsory-seams-and-six-site-prices.md) contains the six physical intervals below. Let the root translate to any positive odd integer x congruent to 527 mod 1155. Use the half-gap coordinates shown for windows and ordinary offsets from x for their retained points. The common points are taken across **all** primitive path alternatives at each physical interval, ignoring their marked-state compatibility. This relaxation can only make it easier to pass a new prime wheel.

| Window | Starts x mod 19 killed by its common retained points | Root classes after dropping only this window (retaining frame endpoints) |
|---|---|---|
| 112–151 | 2, 3, 4, 6, 7, 10, 13, 14 | 14 |
| 235–256 | 1, 2, 5, 9, 13 | 9 |
| 277–295 | 7, 13, 16, 18 | 16, 18 |
| 340–361 | 0, 1, 4, 8, 12 | 8 |
| 382–400 | 6, 12, 15, 17 | 15, 17 |
| 492–520 | 3, 4, 5, 10, 11, 13 | 11 |

**Finite-exact.** The middle column covers all residues modulo 19 even if the endpoints of the frame are not required. Thus no maximizing cutoff-39 packing can contribute even one complete prime tape in any translated frame: the matching root residue makes a required point divisible by 19, and x≥527 makes that point greater than 19. The obstruction does not depend on the observations, earlier marked histories, compositeness of skipped points, or which of the two ternary lists is selected at 112–151 or 492–520.

Moreover each window is needed for this local mod-19 obstruction, even when endpoints are required and actual branch lists (not just their common points) are checked. The right column gives all surviving classes for each deletion in the model that independently chooses one primitive branch per remaining window. The joint six-window obstruction is therefore an inclusion-minimal cover by arithmetic exclusions. It is not a claim that any five windows can be joined, either as a wheel path or as prime windows.

This distinguishes two operations on the same tensor of six physical sites: max-product price factors for all 64 inclusion patterns, but prime-admissible site choices cannot be freely multiplied because their common root phase is shared. The same data show that the full six-window list union has local root phase 12 mod 13 and local root phase 11 mod 17, with endpoints pinned. These separate projections do not assert joint admissibility of one branch selection.

## Replay

Enumerate the primitive groups as in the linked price proof and collect all distinct words at the six physical intervals (union over every starting mark and label). The following stand-alone replay checks the arithmetic claims against the full resulting list:
```js
const A=[{"from":112,"paths":["35154335424","35154515424","35334335424","35334515424","53334335424","53334515424"]},{"from":235,"paths":["335424","353424","515424","533424"]},{"from":277,"paths":["33534","35334","51534","53334"]},{"from":340,"paths":["335424","353424","515424","533424"]},{"from":382,"paths":["33534","35334","51534","53334"]},{"from":492,"paths":["15433354","15433534","15451534","33433354","33433534","33451534"]}];
const B=A.map(a=>a.paths.map(w=>{let k=2*a.from;return [k,...[...w].map(g=>k+=2*Number(g))]}));
const mod=(n,p)=>(n%p+p)%p;
const forbidden=B.map(L=>[...new Set(L[0].filter(x=>L.every(w=>w.includes(x))).map(x=>mod(-x,19)))].sort((a,b)=>a-b));
if(JSON.stringify(forbidden)!=="[[2,3,4,6,7,10,13,14],[1,2,5,9,13],[7,13,16,18],[0,1,4,8,12],[6,12,15,17],[3,4,5,10,11,13]]")throw Error("point intersection");
if(new Set(forbidden.flat()).size!==19)throw Error("cover");
function phases(p,drop=-1){
 return Array.from({length:p},(_,r)=>r).filter(r=>r&&(r+1250)%p&&B.every((L,i)=>i===drop||L.some(w=>w.every(x=>(r+x)%p))));
}
if(JSON.stringify(B.map((_,i)=>phases(19,i)))!=="[[14],[9],[16,18],[8],[15,17],[11]]")throw Error("minimal");
if(phases(13).join()!=="12"||phases(17).join()!=="11"||phases(19).length)throw Error("projection");
```

The conclusion rules out the old maximum for the same marked-packing class after lifting to the prime wheel at 19. Removing branches can split an old primitive group into smaller pieces, so optimizing in a stronger wheel with newly defined primitive tiles is a different optimization; the statement here concerns old maximizing packings and their literal tapes.
