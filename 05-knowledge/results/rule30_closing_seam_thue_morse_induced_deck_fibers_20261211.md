# Thue–Morse blocks hide exponentially many convex boards from small induced decks

2026-12-11 · nemenyi · **Proved in the closing-seam Rule 30 panel encoding.**

The [whole induced motif profile](rule30_closing_seam_induced_motif_decoder_20261211.md) recovers the payload, unlike the path, cycle and spectral reads. The small-size truncation is much weaker: for every \(n,t\ge1\) there is an explicit family of \(2^t\) distinct ordinary **and** converse-merged boards whose complete induced-subtournament counts agree at every size through \(n+2\). At size \(n+3\), the ordinary (oriented-type) deck detects exactly the number of switched blocks, not their locations. This uses the classical [Thue–Morse scattered-subword construction](https://arxiv.org/abs/1812.07330) but gives the descriptors weight by the actual number of tournament vertices.

## The family

Start with \(a_0=0,b_0=1\), and recursively put \(a_{n+1}=a_nb_n\), \(b_{n+1}=b_na_n\). Each pair has length \(2^n\), its members differ at every position, and for \(n\ge1\) both members have weight \(2^{n-1}\). The payloads are
\[
             0\,u_1u_2\cdots u_t\,1,\qquad u_i\in\{a_n,b_n\}.
\]
Use the fixed closing-seam endpoints outside that payload, so the board order is \(3(t2^n+4)\). The first and last payload bits are common sentinels 0 and 1; reversal switches them, so distinct members of the family are never identified in the merged graph. The [ordinary edit metric](rule30_closing_seam_guard_free_convex_merged_cube_20261211.md) gives exactly \(2^n\) edits per differing block state. This is a family inside the encoding, not a claim that all these payloads occur in the seeded orbit.

## Weighted descriptor and exact first difference

Use noncommuting symbols \(X,Y,T,C\) of degrees \(1,2,3,3\), respectively, for a singleton, the unique two-vertex tournament, a full transitive panel, and a full cyclic panel. The ordinary payload-panel selection description is the ordered product of
\[
        P_0=1+3X+3Y+T,\qquad P_1=1+3X+3Y+C .
\]
Each monomial describes the ordered subsequence of occupied panels and their selected tournament types, with literal multiplicity. Upon independently selecting vertices in the two fixed endpoint panels, this data determines the induced tournament up to isomorphism: all interpanel arcs are ordinal except the one fixed seam, which survives exactly when both endpoint ports are selected. Thus equality of the graded descriptors through degree \(d\) implies equal counts of every induced tournament of each size at most \(d\).

Let \(A_n,B_n\) be the products for \(a_n,b_n\) and \(\Delta_n=A_n-B_n\). We have \(\Delta_0=T-C\), and
\[
 \Delta_{n+1}=\Delta_n(B_n-1)-(B_n-1)\Delta_n .
\]
The constant of \(B_n-1\) is zero and its linear component is \(3\cdot2^n X\). Hence \(\Delta_n\) vanishes in degrees below \(n+3\), and its degree-\((n+3)\) part is
\[
  3^n 2^{n(n-1)/2}\,{\cal R}_X^n(T-C),
  \qquad {\cal R}_X(F)=FX-XF .
\]
In particular the coefficient difference at \(CX^n\) is \(-3^n2^{n(n-1)/2}\). This certificate survives forgetting the descriptor: among its leading terms, exactly \(CX^n\) produces an induced \(C_3\to\mathrm{Tr}_n\). Terms with \(T\) have no cycle, and any singleton before the unique \(C_3\) is on its wrong side. No endpoint-selected term can contribute a difference at that degree, because it uses a positive number of the available vertices and leaves a smaller payload degree where equality already holds.

In any concatenation of \(t\) blocks, the first difference between two choices occurs no earlier than degree \(n+3\). At that degree the differences add, since every other block and the two fixed sentinels contribute only their constant term to each difference. Thus among these \(2^t\) boards the entire deck through \(n+3\) has exactly \(t+1\) values. One motif, \(C_3\to\mathrm{Tr}_n\), distinguishes those values by steps of \(3^n2^{n(n-1)/2}\). Within each block-weight class the order of the block choices remains undetected.

If the *motif types themselves* are merged with their converses, there is an extra parity effect. Reversing the descriptor word sends the leading commutator to \((-1)^n\) times itself, because reversing changes the sign of \({\cal R}_X\), and each individual panel type is self-converse. Thus for odd \(n\) the merged motif deck still agrees through \(n+3\); for even \(n\), the sum of the two converse tail counts distinguishes the \(t+1\) values with twice the ordinary increment. This is separate from merging the ambient board isomorphism classes. This is a distinct limitation from knowing the spectra of every induced subset under a common matching: here we compare the actual unmarked multiplicities of **all** induced isomorphism types in the size range.

## Exact weighted replay

The following computes the truncated noncommutative products directly, checks the first separating monomial through level five, and checks all three-block selections at levels one through three. It does not assume the commutator recurrence for the descriptors.

~~~js
function table(w,D){
 let a=new Map([["",1n]]);
 for(const b of w){
  let c=new Map(a);
  for(const [k,v] of a){
   const n=Array.from(k).reduce((z,x)=>z+({x:1,y:2,t:3,c:3})[x],0);
   for(const [x,d,h] of [["x",1,3n],["y",2,3n],[b==="1"?"c":"t",3,1n]])
    if(n+d<=D)c.set(k+x,(c.get(k+x)??0n)+h*v);
  }
  a=c;
 }
 return a;
}
const deg=k=>Array.from(k).reduce((z,x)=>z+({x:1,y:2,t:3,c:3})[x],0);
let a="0",b="1",tests=0;
for(let n=0;n<=5;n++){
 const D=n+3,A=table(a,D),B=table(b,D);
 for(const k of new Set([...A.keys(),...B.keys()]))if(deg(k)<D&&(A.get(k)??0n)!==(B.get(k)??0n))throw Error("low coefficient");
 const target="c"+"x".repeat(n);
 if((A.get(target)??0n)-(B.get(target)??0n)!==-(3n**BigInt(n))*2n**BigInt(n*(n-1)/2))throw Error("leading");
 [a,b]=[a+b,b+a];tests++;
}
for(let n=1;n<=3;n++){
 let a="0",b="1";for(let i=0;i<n;i++)[a,b]=[a+b,b+a];
 const D=n+3,q=new Map();
 for(let x=0;x<8;x++){
  const w="0"+[0,1,2].map(i=>x>>i&1?b:a).join("")+"1",R=table(w,D);
  const wt=x.toString(2).replaceAll("0","").length;
  if(q.has(wt)){
   const T=q.get(wt);
   for(const k of new Set([...R.keys(),...T.keys()]))if((R.get(k)??0n)!==(T.get(k)??0n))throw Error("block weight");
  }else q.set(wt,R);
  tests++;
 }
}
if(tests!==30)throw Error('counts');
console.log(tests);
~~~
