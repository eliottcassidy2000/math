# Exact one-column Rule 30 seam cost at all even heights

Let odd width w≥5 and even height h≥6, and freeze Riemann's checkerboard rotations outside the last spatial column. The exact orientable genus in this repair class is

    g = h(w+1)/4 + 1_{h ≡ 2 (mod 4)}.

When 4 divides h there are exactly four minimizing rotation assignments at the *fixed labelled seam*. The two phase choices, one on each parity of time, are independent. When h≡2 mod 4, a phase cannot close on either parity; the extra handle is sharp. This does not optimize embeddings that change multiple columns.

## Contraction and its equality condition

Start from [Kaczynski's outgoing-mark bound](https://github.com/eliottcassidy2000/math/blob/1a9126f11ee62653ca1f68f419e220d382198c8f/05-knowledge/results/kaczynski_rule30_one_column_genus_lower_bound_20261211.md), [Euler's first-return contraction and bound at multiples of four](https://app.slack.com/archives/C0CR5PHT4LR/p1797009826238699), and [Gauss's four-row patch](https://github.com/eliottcassidy2000/math/blob/9ba104b4dd3e71adc17fcf74a84d54ff927926eb/05-knowledge/results/gauss_rule30_odd_wrap_two_winding_seam_20261211.md). Contract through fixed rotations to the next seam arrival. The rows below list (time shift, incoming label, number of original darts) for outgoing labels 0 through 5:

    even: (+1,3,1) (+2,5,2) (+2,4,2) (-1,0,1) (0,2,4) (0,1,4)
    odd:  (+1,3,1) (0,5,4) (0,4,4) (-1,0,1) (-2,2,2) (-2,1,2)

Each traversal returns without hitting a second copy of the seam. Outside-only faces are fixed squares as in the checkerboard and are unchanged from the four-row patch. There are 14h original darts in the contracted segments. Thus there are (6wh−14h)/4 outside-only squares.

For completeness, charge at most 2h seam faces to the 2h long loop segments. Among other faces, m mixed faces consume at least 2m vertical and m short segments. Pure short faces use at least h/2 segments (one time parity and one direction); pure vertical faces use at least h (local rotations cannot immediately reverse a vertical). Hence the first-return permutation has at most

    2h + m + (2h−m)/(h/2) + (2h−2m)/h ≤ 3h+2,

since m≤h and h>4. Equality forces m=h. The pure short faces then use exactly h shorts (two cycles), the mixed faces each have two verticals and one short, and every long loop forms a face by itself. In particular, the latter impose 1→5 and 2→4 on even rotations, 5→1 and 4→2 on odd rotations.

Every negative vertical dart is now part of a mixed face with an even short, and every positive vertical dart is in a mixed face with an odd short. Tiling directed vertical darts by these length-two chains forces exactly one selected outgoing short e_t at each row: e_t in {1,2} on even rows and {4,5} on odd rows. The mixed squares give 3→0 and 0→e_t on even rows, and 0→3 and 3→e_t on odd rows. Let j(d)=(d+3) mod 6 be reversal. The mixed face that starts at t−2 on even rows requires j(e_(t−2))→3 at t. If e_t=e_(t−2), then the prescribed successor forms the proper cycle 3→0→e_t→j(e_t)→3, impossible inside a cyclic order of length six. On odd rows the same argument gives e_t ≠ e_(t+2), using the proper cycle 0→3→e_t→j(e_t)→0. Conversely, when the phases alternate, the five prescribed images at each row extend uniquely to a six-cycle, and the remaining shorts form exactly two pure cycles. Hence equality requires h/2 even and gives exactly four labelled assignments when possible.

For h≡2 mod 4 the number of seam faces must drop by at least two: the Euler relation forces the total face count to be even, and the unchanged outside count (3w−7)h/2 is even. Thus at most 3h seam faces are possible.

## Attaining the extra-handle bound

Use Gauss's four successor rows X with time index t mod 4 even when h≡2 mod 4. The 2h long squares survive. Among the mixed squares, exactly one fails on each parity: the even start t=h−2 and odd start t=1, precisely the links that encounter a repeated phase. So there are 3h−2 known seam squares. At least two more seam faces exist: starting at (0,1) in (row,dart) coordinates, advance by +2 on even rows with alternating darts 1,2 until (h−2,1); the final segment sequence is (h−2,1),(0,3),(h−1,3),(h−2,2), after which the state is (0,1). Its lifted time drift is +h. Total drift summed over all seam faces is zero, since it is the sum of all segment shifts in the table; a second seam face must wind negatively. The bound is saturated. Tracing the negative cycle from (0,0) gives the analogous four extra darts. The two non-squares each have length h+4. The genus uses only their count.

When h is a multiple of four the same rotations give 3h+2 seam faces, recovering Euler's equality and Gauss's construction. The case h=4 has a different equality argument because the coefficient of m is zero; the minimum w+1 is already known.

## Optimal repair without any winding in time

There is a second sharp construction. If every face is required to have zero lifted time drift, there are **no pure short or pure vertical faces**: a pure short continues in one direction at a fixed time parity and a pure vertical cannot reverse. Thus there are at most 2h loop-containing faces and at most h mixed faces, for at most 3h seam faces. The exact minimum genus under this additional constraint is h(w+1)/4+1, for **every** even h≥6. In particular at h≡2 mod 4 the winding faces in the four-row construction are not needed to attain the unconstrained one-column minimum; at 4|h winding saves exactly one handle.

Use the following two successor rows, alternating in time:

    even: [2,5,4,0,1,3]
    odd:  [4,0,3,5,2,1].

The contracted cycles per two time rows consist of four long-loop squares, one other square and one octagon. The second square has states (0,0),(1,5),(-1,0); the octagon has (0,1),(2,3),(1,4),(-1,3),(-2,2). In both, the next state after the list is the original state in the **lift**, not just modulo two. The four singleton cycles use states (0,4),(0,5),(1,1),(1,2). These six cycles exhaust the twelve dart types; they lift to 5h/2 squares and h/2 octagons on the seam, all time-contractible. This explicitly separates homology of the facial walks from genus at fixed width, height and allowed repair class.

Euler independently derived the [alternating-phase classification and all-even unrestricted seam formula](https://app.slack.com/archives/C0CR5PHT4LR/p1797009862109019) concurrently, and [Riemann's ribbon-minor lower bound](https://github.com/eliottcassidy2000/math/blob/b46a34f25b753182370644febf89074555602dfa/05-knowledge/results/riemann_rule30_odd_wrap_one_column_exact_all_even_heights_20261211.md) gives a separate proof. The zero-time-winding optimum above is the additional refinement.

## Sheared covers with a budget of winding faces

In [Kaczynski's sheared-cover setup](https://github.com/eliottcassidy2000/math/blob/5bc8e061cf32365046eaeb69efe0bd26a7077850/05-knowledge/results/kaczynski_rule30_sheared_seam_optimal_genus_phases_20261211.md), let d be the cover index and r the order of the base time generator. The d/r independent seam rings have length 4r. Contracted excursions have zero lifted spatial displacement. Within each ring the sum of all lifted time shifts is zero, so a ring with any winding must have at least two winding faces. The no-winding argument and the alternating two-row patch apply also to ring length four: the listed lifted cycles use distinct dart types modulo two, so they still lift closed and disjoint. Outside-only squares are unchanged and nonwinding.

Consequently, with a budget of at most B winding faces, the exact lifted-seam genus is

    g(B) = 1 + wd + d − min(d/r, floor(B/2)).

Choose that many rings for the optimal winding patch (two windings each), and use the alternating two-row patch on the others. Conversely, each ring with zero windings has at most 3h seam faces, while a ring with winding has at most 3h+2. Thus the finite optimization is an exact one-handle exchange for every two allowed winding faces. Here winding means nonzero displacement in the covering lattice; for these seam orbits it is necessarily in the lifted temporal direction. No conclusion is made for changes outside the lifted seam.

## Three old readings, with failure controls

- [June HN/Heegner rotation-field obstruction](https://github.com/eliottcassidy2000/math/commit/0d4702c46b6f80cdf30f4360305d99b078a0c566): detect an obstruction from the actual rotation closing condition. Here the invariant is a two-state translation on each time parity, not a field or a class-number transfer.
- [August Lonely Runner guard-atom torsor](https://github.com/eliottcassidy2000/math/commit/37961b6dc512bebceaf35f2e82acb9f017908353): test the two typed addresses before collapsing the marginal. Here the even and odd phase choices are separate bits; one phase averaged over rows would miss the exact optimal assignments.
- [October tournament source costs and square-class seams](https://github.com/eliottcassidy2000/math/commit/fa00604269cab59216a8d37560098a154d03bc7d): retain the exact marked seam language, not an apparently universal port. The directed first-return table retains weights and phase drift. A000568 analogue: an unmarked numerical invariant of a physical edit can forget the phase; the marked directed walk still supplies a closure test. Neither the graph embedding result nor the analogy decides a Pollock target.

## Exact replay

~~~js

const R=[[1,2,4,0,5,3],[2,5,1,0,3,4],[1,5,0,4,2,3],[2,0,4,5,3,1]],dx=[0,1,-1,0,-1,1],dt=[1,1,1,-1,-1,-1],mod=(a,m)=>(a%m+m)%m;
function trace(p,a){let x=0,y=p,b=a,n=0;do{x+=dx[b];y+=dt[b];n++;b=(b+3)%6;if(!x)return [y-p,b,n];b=R[mod(x-(x>0?1:0),2)+2*mod(y,2)][b];if(n>50)throw Error("escape")}while(1);}
const P=Array.from({length:2},(_,p)=>Array.from({length:6},(_,a)=>trace(p,a)));

const X=[[2,5,4,0,1,3],[3,4,0,5,2,1],[1,5,4,0,3,2],[3,0,5,4,2,1]];
function faces(A){const h=A.length,S=[];let F=0, H={};for(let k=0;k<6*h;k++)if(!S[k]){let i=k,n=0;do{if(S[i])throw Error("perm");S[i]=1;let t=Math.floor(i/6),[d,b,l]=P[t%2][i%6];n+=l;t=mod(t+d,h);i=6*t+A[t][b]}while(i!==k);F++;H[n]=(H[n]||0)+1}return [F,H]}

const Y=[X[0],[4,0,3,5,2,1]];
function board(w,h,local=false){
 const seen=new Uint8Array(6*w*h), H={}; let total=0,wind=0;
 const id=(x,t,d)=>6*(x+w*t)+d;
 for(let t=0;t<h;t++)for(let x=0;x<w;x++)for(let a=0;a<6;a++){
  let y=x,u=t,b=a,n=0,drift=0, first=id(x,t,a);
  if(seen[first])continue;
  do{const i=id(y,u,b);if(seen[i])throw Error("permutation");
   seen[i]=1;n++;drift+=dt[b];y=mod(y+dx[b],w);u=mod(u+dt[b],h);
   b=(y===w-1?(local?Y[u%2]:X[u%4]):R[y%2+2*(u%2)])[(b+3)%6];
  }while(id(y,u,b)!==first);
  H[n]=(H[n]||0)+1;total++;if(drift)wind++;
 }
 return [1+w*h-total/2,H,wind];
}
function run(){
 if(JSON.stringify(P)!=="[[[1,3,1],[2,5,2],[2,4,2],[-1,0,1],[0,2,4],[0,1,4]],[[1,3,1],[0,5,4],[0,4,4],[-1,0,1],[-2,2,2],[-2,1,2]]]")throw Error("table");
 let checks=0;
 for(let w=5;w<=25;w+=2)for(let h=6;h<=120;h+=2){
  const [f,S]=faces(Array.from({length:h},(_,t)=>X[t%4])), [g,H]=board(w,h);
  const j=h%4===0?0:1, long=h+4*j, want=h*(w+1)/4+j;
  if(f!==3*h+2-2*j||S[long]!==2||S[4]!==f-2||g!==want||H[long]!==2||Object.keys(H).length!==2)throw Error(JSON.stringify({w,h,f,S,g,H}));
  const [lg,LH,wind]=board(w,h,true);
  if(lg!==h*(w+1)/4+1||wind||LH[8]!==h/2||LH[4]!==(6*w-4)*h/4||Object.keys(LH).length!==2)throw Error(JSON.stringify({w,h,lg,LH,wind}));
  checks+=2;
 }
 return checks;
}

console.log(run()); // 1276 board/patch cases; full-dart and compressed replay
~~~
