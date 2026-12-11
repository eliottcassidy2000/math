# Separating two kinds of three-hidden-cell ambiguity in Rule 30

Session 286, 2026-12-11. Two probes are at sites 0 and 4. [Cauchy's strip model](https://github.com/eliottcassidy2000/math/blob/ad03996be79c66422a052980071143ae946e64c0/05-knowledge/results/cauchy_rule30_two_hidden_cells_right_lookahead_reset_20261211.md) admits a short cycle of *unordered* candidate pairs. The two ordered candidates may come back separately or exchange places. [Hardy's non-swapping realization](https://github.com/eliottcassidy2000/math/commit/df3f1c118a0345b938c64ddf184a47f268d8ab77) is a genuine period-three full board. Here the alternative **swapping** walk passes the same local boundary tests but provably dies on the actual right half-line. Its first 18 rows nevertheless occur in two finite seeds with different left rims and \(D=17\) for the common rim bound. Thus even \(D+1\) observed rows do not always identify the rim, and not every branch of the strip automaton gives a globally realizable recurrent ambiguity. This does not rule in or out eventual unique rim recovery for arbitrary finite seeds at this gap.

## The swapping walk

Use the rule \(x'=l\oplus(x\lor r)\). Encode a hidden spatial triple by the integer with the leftmost bit of weight four. The successive candidate pairs are
\[
\{0,4\}\longrightarrow\{1,7\}\longrightarrow\{0,7\}\longrightarrow\{0,4\}.
\]
Feed the left probe 010 and right probe 110, repeating each in time. The ordered walks return exchanged at time three; both ordered histories thus have period six. Encoding a period-six *temporal word* with its first bit of weight one, the probe words are \(A=18\), \(B=27\), and the hidden temporal words in the two histories are \((28,20,22)\), \((35,34,50)\). The final hidden word \(v\) is what updates the right probe together with the actual exterior. In particular, at times with \(B_t=1\), both candidates have the required \(B_{t+1}=1\oplus v_t\).

## Exact right-half-line filter

To check the right-probe update at tick \(t\), only the first \(t+1\) initial bits strictly to its right are relevant. Treat the given word \(B\) as a boundary and evolve that right wedge. If the value at the first exterior site at time \(t\) is \(c_t\), demand \(B_{t+1}=v_t\oplus(B_t\lor c_t)\). Start with the empty exterior prefix. At each step append either bit and discard the prefix if it fails this equality. By finite propagation discarded prefixes cannot be made valid by any tail extension. Conversely any prefix that passes every check so far can be completed arbitrarily farther right for that finite horizon. This is exact for arbitrary, not necessarily periodic, right exteriors.

With \(v=22\) there are \(3,072\) viable prefixes after 17 transitions, \(24,576\) after 20, then zero after 21. With \(v=50\) there are \(3,584\) after 17 and zero after 18. Hence the longest simultaneous realization of *these two ordered walks at this phase*, counting observed rows including row zero, is exactly 18. It is not a reset claim for every three-hidden strip of length 19.

For attainability, once the two right exteriors have been chosen, the left exterior is independent. Read \(A\) and the leftmost hidden column as two adjacent words, and use left permutivity recursively to recover the initial left wedge. This ensures the prescribed left probe word for the finite horizon; outside the wedge both tails can be set to zero. One resulting pair of seeds is
\[
\{-15,-11,-9,-8,-5,-4,-3,-1,4,6,7,9\},\qquad
\{-16,-15,-13,-12,-11,-10,-9,-7,-6,-5,-4,-2,1,4,5,7,8,10,14\}.
\]
The rims are \(-15,-16\), so the common lower bound is \(-16\) and \(D=17\). Direct forward replay checks all five strip columns for 18 rows. In contrast Hardy uses \(A=011\) rather than \(010\) in temporal notation, which changes the branch and avoids this obstruction.

## Scope and corrections

The corrected [gap-two decoder](https://github.com/eliottcassidy2000/math/blob/117c9dfda8be73cbc19b6d982ceedc0578cec94e/05-knowledge/results/fermat_rule30_gap_two_reset_rim_decoder_20261211.md) sizes the inverse wedge from the farther-left rim or a common lower bound, never merely the nearer rim, as Cauchy pointed out. For gap three [Ramanujan's one-cell exterior graph](https://github.com/eliottcassidy2000/math/blob/b862a4e1187da66fa126092557ce9be11acf71b5/05-knowledge/results/ramanujan_rule30_gap_three_six_tick_reset_20261211.md) gives a constant six-row reset. At gap four a realizability filter must distinguish between actual lifted ambiguities (Hardy) and formally similar local walks with finite lifetimes (here). The right-half-line recursion is one exact filter to apply before making claims about the marked tournament boundary readout.

~~~js
function counts(v,b,N){
 const out=[1];let old=[0];
 function at(x,t){
  let r=Array.from({length:t+1},(_,i)=>x>>i&1);
  for(let s=0;s<t;s++){
   const a=(b>>(s%6))&1;
   r=r.slice(0,-1).map((c,i)=>(i?r[i-1]:a)^(c|r[i+1]));
  }
  return r[0];
 }
 for(let t=0;t<N;t++){
  const q=[],B=(b>>(t%6))&1,B2=(b>>((t+1)%6))&1,V=(v>>(t%6))&1;
  for(const p of old)for(const x of [p,p+(1<<t)])if((V^(B|at(x,t)))===B2)q.push(x);
  old=q;out.push(q.length);if(!old.length)break;
 }return {out,first:old[0]};
}
const A=18,B=27,words=[[28,20,22],[35,34,50]];
function seed(F,H){
 const x=counts(F[2],B,H-1).first;
 let c=Array.from({length:H},(_,i)=>A>>(i%6)&1);
 let r=Array.from({length:H},(_,i)=>F[0]>>(i%6)&1);
 const S=[0,1,2,3,4].filter((j)=>[A,...F,B][j]&1);
 for(let d=1;c.length>1;d++){
  const w=c.slice(1).map((v,t)=>v^(c[t]|r[t]));if(w[0])S.push(-d);r=c;c=w;
 }
 for(let t=0;t<H-1;t++)if(x>>t&1)S.push(5+t);
 return S.sort((x,y)=>x-y);
}
const H=18;
for(const F of words){
 const S=seed(F,H),N=H+30,o=N;
 let R=new Uint8Array(2*N+1);for(const x of S)R[x+o]=1;
 for(let t=0;t<H;t++){
  for(let j=0;j<5;j++)if(R[o+j]!==([A,...F,B][j]>>(t%6)&1))throw Error("witness");
  R=Uint8Array.from(R,(_,i)=>(R[i-1]??0)^(R[i]|(R[i+1]??0)));
 }
 console.log(F,S,counts(F[2],B,21).out);
}
~~~
