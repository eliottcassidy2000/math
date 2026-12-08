# Three exact +400 moves: a scalar phase, a parity window, and a tournament seam

This unifies the older [20/400 divisor-geometry atlas](micro_macro_descent_atlas_20261205/ALIQUOT-20-PROJECTIVE-400-AND-FERMAT-32.md), [mod-12 quadruples and 48/648 carry](micro_macro_descent_atlas_20261205/MOD12-PACKETS-48-648-VALUATION-CARRY.md), and [four-inside-ten backward seam](ten_vertex_quartet_seam_recursion_20261208.md). The transports below are exact in their declared settings. No identification of the Collatz graph with a Moore graph is needed.

## 1. The projective +400 really is a three-phase clock

The old arithmetic chain is
    343=7³, sigma(343)=1+7+49+343=400=20²,
    sigma(400)=sigma(16)sigma(25)=31²=961,
    s(400)=561=3·11·17, sigma(20)=42.
The affine and infinity pieces have 343 and 57 points. The square 400 is not a fourth power; the factorization 2^4·5² controls its exact binary resolution. The other square projective repunit in the [older Ljunggren argument](micro_macro_descent_atlas_20261205/ALIQUOT-20-PROJECTIVE-400-AND-FERMAT-32.md) is 121=11², from PG(4,3).

Use a single cyclic chain of quotients of F_(7^4)^×. Nonzero vectors number 2400; identify only sign to get 1200 addresses, then identify all F7 scalars to get the 400 points of PG(3,7). A Singer generator writes these as Z/2400 → Z/1200 → Z/400. Each point has three sign-free phases. The fourth powers of F7 units are exactly {1,2,4}; they act freely on the three phases. Addition of 400 in the 1200-wheel is one generator of this action. Concretely if g is the Singer lift, g^400 is a generator of F7^×, and modulo sign has the same action as its fourth power (exponents 400 and 1600 agree modulo 1200). The phase is relative to a lift of the point, not an absolute chosen scalar representative.

Addition of 25 makes **25 cycles of length 48** in the same wheel. Each sixteen steps of this smaller clock perform +400, changing the phase without changing the projective point. This is the projective version of retaining a phase bit until a division has spent it.

## 2. The same +400 changes the ternary row but preserves four exact Collatz decisions

Use the shortcut n/2 on even n and (3n+epsilon)/2 on odd n, either fixed sign. Two starts differing by 400 have the same first four parities, since v2(400)=4, and after four steps their difference is
    25·3^s,
where s counts the odd steps among the four. It is odd, so the fifth decisions are different. This follows inductively by dividing the difference by two at each confirmed branch and multiplying by 3 at each odd one. Meanwhile +400 adds 1 modulo 3: on the initial mod-12 chart it rotates the row and keeps the column. In particular the 4 and 8 unit quadruple cells run through each other and the 0 row. At mod48 the action is exactly +16. All four parity bits and the initial ternary row are recoverable from mod48; each of its 48 addresses has 25 lifts modulo1200.

Hence the projective sign-free phase clock and this residue clock are equivariantly identifiable **as marked finite clocks**, by using the same cyclic index. This does not turn the Collatz map into field scalar multiplication or a map on projective points. One convention for the 16 dyadic readings is the eight fixed-spine four-tournament chord words plus a named extra bit. The fourth bit is real: the three free chords alone cannot store four parity decisions, and +400 preserves all four but not the fifth.

## 3. A literal +400 from a four-vertex tile inside ten vertices

For a marked left source use weights (E,O) counting even/odd vertex-length paths from that port, weighted by the Hamilton count of their vertex complement. For a marked right port use paths ending there. In an ordinal join reverse the one edge that runs from the left mark to the right mark. The [proved backward-seam rule](chanpak_whip_seam_20261115/BACK_CROSS.md) is
    gain = 2(E_left O_right + O_left E_right)
         = S_left S_right − d_left d_right,
    S=E+O, d=O−E.
This is the same two-coordinate locality used in the earlier four-inside-ten seam, but it can place the exact price at 400.

- **Ten sites.** Use the strong E4 as left component, row masks (6,12,8,1), port 0. For the right use the converse of the six-site rows (14,44,56,48,35,1), port 4 (global 8). The endpoint weights are (3,4) and (26,32). Thus one physical arc changes **185→585**, with gain 7·58−1·6=400. Both original components are strong and the seam makes the whole result strong.
- **Twelve sites.** A marked six-site block with masks (54,60,56,49,32,0) and port 3 has (E,O)=(10,10) and height 5. Join it to its converse and reverse the 3-to-9 seam. The gain is **20²=400**, changing **25→425**. Here the purely balanced product really does use the two twenties.
- **Same height, different future.** The old ten-site extreme seam with one diamond in each quartet also has height 585. Its two-bin cover count is 21888, whereas the new 585-board has 25056. One common outer wrap makes them 22473 and 25641. The scalar total cannot recover which comparison pattern created it.

## 4. What transfers to the conditional Moore work

The [400-coclique trade star](moore_midpoint_20261125/PROJECTOR-CODE-AND-TRADE-STARS.md) already gives exactly 400 nearest leaves, and 295 pair intersections, when a hypothetical Hoffman-tight coclique carries the actual PG(3,7) line design. It is a star (not just 401 sets), and the center cannot be interchanged with a leaf. The [42-strip rule](micro_macro_descent_atlas_20261205/ALIQUOT-20-PROJECTIVE-400-AND-FERMAT-32.md) uses 57 infinity owners, with 49 affine lines and seven named holes per pair. The [recent 3193-point local cap](metagraph_line_ports_square_sum_moore_trade_20261208.md) has a different 400: it bounds a family of possible local transverse lines. Neither assumption is inferred simply from the +400 clock.

There is a separate exact extension of the [two-bank Moore decoder obstruction](moore_tournament_products_5_10_50_20261130/README.md). Suppose a degree-57 Moore graph could be partitioned nontrivially so that each two fibers are either disconnected or joined by one perfect matching. Connectedness makes their sizes equal. A common neighbor of two vertices in one fiber must lie inside that fiber, so the internal degree t and size s satisfy s=t²+1. With m fibers the quotient has degree 57−t. For a nonadjacent quotient pair it must have s common-neighbor fibers to reach all s slots; for an adjacent pair it must have s−1−2t, since one route is direct and 2t use an internal edge on either side. Thus the only surviving possibilities are **C5 fibers over srg(650,55,0,5)** and **Petersen fibers over srg(325,54,3,10)**. A two-site fiber would give negative lambda. Hoffman–Singleton fibers would give srg(65,50,35,50); nonadjacent vertices then have equal neighborhoods, forcing complete multipartite parts of size 15, which cannot partition 65. The surviving two quotient parameter sets are [listed](https://aeb.win.tue.nl/graphs/srg/srgtab601-650.html) [as unknown](https://aeb.win.tue.nl/graphs/srg/srgtab301-350.html), not as Moore constructions.

For the C5 model the actual edge comparison forces affine multipliers ±2 mod5: a matching must take its source pentagon to the complement of the target pentagon, or two internal routes would collide. Thus any quotient square return has slope ±1 and no fixed points (a fixed point would be a graph square); it must be a nontrivial translation. Every quotient pentagon return has slope ±2 and hence one fixed point and one four-cycle. The projected square therefore lifts to a single 20-cycle, and a projected pentagon lifts to a 5-cycle and a 20-cycle. Those two types generate F20 as based holonomy, since quotient squares and pentagons exist (the connected triangle-free diameter-two quotient is not complete bipartite). This mirrors the difference between a shared count and a compulsory relative transport. The three scalar phases on PG(3,7) do not imply that either matching-fiber architecture exists.

## Exact replay (JavaScript)

```js
const check=b=>{if(!b)throw Error("failed")};
const S=7**4-1;check(S===2400&&S/2===1200&&S/6===400);
let T=(n,e)=>n%2?(3*n+e)/2:n/2;
for(let e of [-1,1])for(let n=2;n<98;n++){
  let x=n,y=n+400,s=0;
  for(let j=0;j<4;j++){check(x%2===y%2);s+=x%2;x=T(x,e);y=T(y,e);}
  check(y-x===25*3**s&&(y-x)%2===1);
}
function F(R){
  let n=R.length,M=(1<<n)-1,D=Array.from({length:M+1},()=>new Int32Array(n));
  for(let i=0;i<n;i++)D[1<<i][i]=1;
  for(let m=1;m<=M;m++)for(let i=0;i<n;i++)if(D[m][i])
    for(let q=R[i]&~m;q;){let b=q&-q;q^=b;D[m|b][31-Math.clz32(b)]+=D[m][i];}
  let h=D.map(r=>r.reduce((a,b)=>a+b,0));h[0]=1;
  return [h[M],h.reduce((s,a,i)=>s+a*h[M^i],0)];
}
let join=(A,B)=>A.map(x=>x|(((1<<B.length)-1)<<A.length)).concat(B.map(x=>x<<A.length));
let conv=A=>A.map((x,i)=>((1<<A.length)-1)^x^(1<<i));
function flip(A,i,j){A=[...A];A[i]^=1<<j;A[j]^=1<<i;return A;}
let X=join([6,12,8,1],conv([14,44,56,48,35,1]));
check(F(X).join()==="185,12032"&&F(flip(X,0,8)).join()==="585,25056");
let Y=[54,60,56,49,32,0];X=join(Y,conv(Y));
check(F(X)[0]===25&&F(flip(X,3,9))[0]===425);
let older=[510,1012,1016,1010,992,832,896,800,512,1];
check(F(older).join()==="585,21888");
```
