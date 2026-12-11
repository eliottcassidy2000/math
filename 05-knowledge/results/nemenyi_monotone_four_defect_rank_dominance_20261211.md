# Adjacent edits maximize the entire rank law through four defects

The [three-defect rank calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797028352624849) and the [four-drop count](https://app.slack.com/archives/C0CR5PHT4LR/p1797028413244119) distinguish short words of shifted monotone single-collision maps on a cycle. Here is a stochastic dominance comparison, including the previously untested intermediate tail at four defects.

**Theorem.** For \(n\ge5\), start with the full alphabet and apply four single-collision monotone maps with independent uniform rotations between them. Replacing all four by adjacent edits maximizes every upper tail of physical image rank. The two possibly nonconstant tails, ranks at least \(n-2\) and \(n-3\), are both strictly improved unless the second and third defects are adjacent. The first and last defects can be arbitrary in the equality case. This also holds at shorter deadlines with the corresponding three-defect criterion. No comparison beyond four defects is asserted.

Normalize each map to collide inputs \(0,1\) at output 0, with missing output \(e\in\{1,\ldots,n-1\}\). On \(U=\{2,\ldots,n-1\}\) it equals \(f_e(x)=x-\mathbf 1_{x\le e}\). Write \(d,e\) for the second and third missing outputs, \(\alpha_d=\mathbf 1_{d=1\text{ or }n-1}\), and \(m=n-2\). Count outcomes over the \(n^3\) rotations. The first map makes one hole. There are exactly 8 outcomes with one final hole, since each remaining step has two safe rotations while there is one hole. The fourth map's missing output cannot change rank at that step; the first map's missing output is erased by uniform rotation before the second.

## Intermediate tail: exactly two holes

For a pair of holes \(P\), there are \(4-\operatorname{adj}(P)\) safe rotations, where \(\operatorname{adj}\) tests cyclic adjacency. From one hole, if the next step drops rank and its missing output is \(d\), the resulting pair is \(\{d,z\}\) for each \(z\notin\{0,d\}\), exactly once. Thus the sum of safe rotations over the new pairs is \(4m-2+\alpha_d\).

A two-hole outcome after four defects drops just once after the first. If that drop is at defect three or four, the counts are respectively \(2(4m-2+\alpha_e)\) and \(4m\). If it is at defect two, the count is
\[
4(4m-2+\alpha_d)-\sum\operatorname{adj}(P'),
\]
the sum being over safe rotations at defect three and over the pairs after defect two. To evaluate it, consider the rotated input holes \(Q\) at defect three. Each \(Q\) has multiplicity 2 before forbidding the two ordered assignments whose original second hole would be 0; a given assignment is forbidden exactly when the oriented difference of the holes is \(d\) (with the matching orientation). The pair \(Q=\{0,1\}\) contributes \((2-\alpha_d)\alpha_e\). The other contributing pairs are \(\{z,x\}\) with \(z\in\{0,1\}\), \(x\in U\), and \(f_e(x)\) adjacent to \(e\). They contribute \(4(2-\alpha_e)-B\), where \(B\) counts the forbidden assignments on these pairs. The result for the two-hole count is
\[
 T_2=28m-20+4\alpha_d+4\alpha_e+\alpha_d\alpha_e+B.
\]
If both defects are adjacent then \(B=1\): the single eligible \(x\) is an end of \(U\) and has exactly one neighbor in \(\{0,1\}\). If only \(e\) is adjacent, \(B\le4\); if only \(d\) is adjacent at most the two end pairs can contribute and \(B\le2\). If neither is adjacent, at most four pairs contribute at most two each, so \(B\le8\). The maximum is strict away from the adjacent case, where \(T_2=28m-10\).

## Bottom tail: exactly four holes

For four consecutive drops, just before defect three the two rotated holes must be distinct \(x,y\in U\), and the oriented assignment from the hole \(d\) excludes \(y=x-d\bmod n\). Their successor holes are \(e,f_e(x),f_e(y)\). From three holes, the count of further drops is \(n-6\) plus the number of cyclic edges between them. Consequently the four-hole count is
\[
 T_4=(n-6)\bigl(m(m-1)-(n-4+\alpha_d)\bigr)
     +2(n-3)(2-\alpha_e)+2(n-4+\alpha_e)-D.
\]
Here \(n-4+\alpha_d\) is the number of forbidden pairs (the size of \(U\cap(U+d)\)); \(D\) is the sum of the three adjacency indicators on those forbidden pairs before removing them. The middle terms sum the indicators over all ordered distinct pairs: \(e\) has \(2-\alpha_e\) neighbors in \(f_e(U)\), and the latter induces \(n-4+\alpha_e\) edges.

For adjacent \(d,e\), \(D=n-2\): the forbidden pairs trace adjacent inputs, with \(n-3\) consecutive pairs in \(U\), and the unique neighbor of \(e\) in \(f_e(U)\) contributes once at the corresponding end. Substitution gives \(T_4=(n-4)^3\). If \(d\) is nonadjacent, \(f_e(x), f_e(y)\) cannot be adjacent on a forbidden pair: on \(U\) the output differences have not contracted and \(f_e(U)\) excludes 0. Thus \(D\le 2(2-\alpha_e)\). If \(d\) is adjacent and \(e\) is not, \(D\le (n-4)+4\), because only the \(n-4\) consecutive input pairs not crossing the skipped output can contribute their own adjacency. Relative to the adjacent value, the increase in \(T_4\) is
\[
 (n-6)(1-\alpha_d)+2(n-4)(1-\alpha_e)+(n-2)-D.
\]
These bounds make it positive for \(n\ge6\) in each of the three nonadjacent cases. At \(n=5\) the exact ordered-pair count is 1 if both are adjacent, 2 if exactly one is, and 4 otherwise (included in the replay).

The two counts settle all upper tails: at least \(n-2\) means one or two holes, and at least \(n-3\) means anything except four. At three defects the only nonconstant tail is controlled by the three-hole count \((n-2)(n-4)+2-\alpha_d\) over \(n^2\) rotations, by summing \(n-4+\operatorname{adj}(P)\) over the pairs after defect two. At one and two defects all normalized letters tie. The finite comparison can therefore be averaged over mixtures with rotational identity steps, conditioning on the positions and choices of the defects.

## Integer replay

Direct propagation of hole sets, compared with the formulas for all second/third pairs at \(n=5,\ldots,19\). Expected: 2,095 comparisons.

~~~js
const pc=x=>{let c=0;while(x){x&=x-1;c++}return c}
function evaluate(n,ds){
 const F=(d,s,H)=>{let Y=(1<<n)-1;const has=x=>H>>((x-s+n)%n)&1;
 Y^=1<<d;if(has(0)&&has(1))Y^=1;
 for(let x=2;x<n;x++)if(has(x))Y^=1<<(x<=d?x-1:x);
 return Y^((1<<n)-1);
 };
 let p=new Map([[1<<ds[0],1]]);
 for(const d of ds.slice(1)){let q=new Map();for(const [H,c] of p)for(let s=0;s<n;s++){let J=F(d,s,H);q.set(J,(q.get(J)??0)+c);}p=q}
 const c=Array(ds.length+1).fill(0);
 for(const [H,v] of p)c[pc(H)]+=v;
 return c;
}
function numbers(n,d,e){
 const adj=(x,y)=>((x-y+n)%n===1)||((y-x+n)%n===1);
 const f=x=>x<=e?x-1:x, al=+adj(0,d),be=+adj(0,e);
 let B=0,D=0;
 for(let x=2;x<n;x++){
  if(adj(f(x),e))for(const z of [0,1]) B+=Number((x-z+n)%n===d)+Number((z-x+n)%n===d);
  let y=(x-d+n)%n;if(y>=2)D+=Number(adj(e,f(x)))+Number(adj(e,f(y)))+Number(adj(f(x),f(y)));
 }
 const m=n-2,K=m*(m-1)-(n-4+al);
 return [28*m-20+4*al+4*be+al*be+B,(n-6)*K+2*(n-3)*(2-be)+2*(n-4+be)-D,B,D];
}
let checked=0;
for(let n=5;n<=19;n++)for(let d=1;d<n;d++)for(let e=1;e<n;e++){
 const actual=evaluate(n,[1,d,e,1]);
 const [two,four]=numbers(n,d,e);
 if(actual[1]!==8||actual[2]!==two||actual[4]!==four)
  throw Error(JSON.stringify({n,d,e,actual,two,four}));
 const [refTwo,refFour]=numbers(n,1,1);
 const adjacent=d===1||d===n-1, nextAdjacent=e===1||e===n-1;
 if((adjacent&&nextAdjacent)?(two!==refTwo||four!==refFour):
      (two>=refTwo||four<=refFour))throw Error("extremum");
 checked++;
}
console.log(checked);
~~~
