# Two selectable arcs carry the return likelihood, but Hamilton path counts erase it

The [nine-clock return law](https://github.com/eliottcassidy2000/math/blob/f03d960be8f102ba4824e4b5216936c41bc34be7/research/paley-nine-mixed-excursion-exact-partner-return.md) has a one-bit optimal test at **one** return. That bit is not sufficient for repeated likelihood comparisons. A two-arc tournament selector gives an explicit carrier that preserves the whole statistical signal while making the total Hamilton-path count identical in law under the two hypotheses.

## One four-vertex chart, with a reusable strong closure

Start with every arc forward in the labeled order 0,1,2,3. Independently reverse (0,2) and (1,3). The four outcomes are, in order 00,10,01,11: transitive; a triangle with a sink; a triangle with a source; and strongly connected. This labels all four isomorphism classes with two arcs. Fix a fifth vertex 4 with 4→0 and 1,2,3→4. The common cycle 0→1→2→3→4→0 makes **all** four completions strong. Their isomorphism types remain distinct, with the following exact audit (canonical word is the least upper-triangle orientation word over relabelings):
```
switches             00   10   01   11
canonical word       64   66   80   81
Hamilton paths        9    9   15   13
Hamilton cycles       1    1    3    2
```

Join successive copies with all arcs from earlier to later copies. The strong components, read in their unique topological order, recover the whole four-letter input without vertex labels. The length-N level thus has 4^N distinct tournaments of order 5N and a literal four-child recursive extension rule. At the subfamily using 00 and 10 alone, there are 2^N distinct ordered records but every one has exactly 9^N Hamilton paths. This is a controlled constant-width family inside the [toothpick extension picture](https://github.com/eliottcassidy2000/math/blob/9fef90553e5c648af46adb87480d226adc2f9b4b/05-knowledge/results/toothpick_grammar_creators_20261116/TOOTHPICK.md), not a claim that all one-vertex extensions branch uniformly.

## The 1/12 bit is optimal once, but not twice

Forget the durations of independent nine-clock excursions and compare their returns to independent uniform permutations. The three relevant classes (3-cycle, transposition, identity) have probabilities respectively (1/4,1/2,1/4) for the actual return and (1/3,1/2,1/6) under uniform. Their likelihood ratios are 3/4, 1, 3/2. The ordered classes are a sufficient statistic at any number of returns because the joint likelihood ratio is the product. Encode identity as 00, 3-cycle as 10, and transposition as 11, using the strong completions above. The unlabelled tournament retains that statistic. Its total Hamilton-path count is 9^(N−J)13^J, where J counts transpositions. Since J is Bin(N,1/2) under both hypotheses, this count sees **zero** of the signal at every N.

At one return, the named-survival bit has probabilities 5/12 and 1/3, giving the exact 1/12 total-variation gap. The *failure* bit gives the signed difference −1/12. At two independent returns, the full ordered classes have TV **19/144** whereas the two named bits have TV **5/48**, a loss of **1/36**. For example, over the two-return product the optimal likelihood test includes the outcomes (identity,3-cycle) and (3-cycle,identity), each with likelihood ratio 9/8; a single named bit does not retain that distinction. These are ordinary rational probabilities, not a regularization of a series.

## A literal ±100 path-count switch

Take two fixed copies of any strong four-vertex tournament in front of a single selector, using the same ordered-component join. Each fixed copy has five Hamilton paths. The transitions 00↔11 in the final core change the total from 25·9=225 to 25·13=325, a signed **±100** using just the two marked arcs, on 13 vertices. This is an additive-gap control alongside the [archived Chan–Pak multiplicative phase constraints](https://github.com/eliottcassidy2000/math/blob/e4d42b60853a410cc9c4f3b4070880ff088c158c/05-knowledge/results/ramanujan_chanpak_all_primes_below_100_joint_lifts_20261211.md); it does not establish a Chan–Pak target. The 19 in the two-return numerator has a different carrier from the 19 appearing in the [exact CM factorization for discriminant −163](https://github.com/eliottcassidy2000/math/blob/be23dd088194dec547a2a3c7785e7fc441d59ace/05-knowledge/results/ramanujan_ogg_torsion_flags_20261203/README.md). Both come with a precise calculation, but neither transfers a π approximation to a return test.

## Replay

```js
function run(){
function analyze(n,word){
 const E=Array.from({length:n},()=>Array(n).fill(0));
 let k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){E[i][j]=(word>>k++)&1;E[j][i]=1-E[i][j];}
 let can=1e9,paths=0,cycles=0,per=[];
 function go(u,v){if(v){for(let j=0;j<n;j++)if(v>>j&1)go([...u,j],v^(1<<j));return;}
 let c=0,t=0;for(let i=0;i<n;i++){if(i>0)t+=E[u[i-1]][u[i]];for(let j=i+1;j<n;j++)c=2*c+E[u[i]][u[j]];}
 if(c<can)can=c;
 if(t===n-1){paths++;cycles+=E[u[n-1]][u[0]];}
 }
 go([],2**n-1);return {can,paths,cycles:cycles/n};
}
const bit=(a,b)=>{let m=0;for(let i=0;i<5;i++)for(let j=i+1;j<5;j++,m++)if(i===a&&j===b)return 1<<m;};
const arc=[bit(0,2),bit(1,3)];let rows=[];
for(let v=0;v<16;v++){
 let w=(1<<10)-1;for(let j=0;j<4;j++)if(v>>j&1)w^=bit(j,4);
 const r=[0,arc[0],arc[1],arc[0]^arc[1]].map(z=>analyze(5,w^z));
 if(r.every(a=>a.cycles)&&new Set(r.map(a=>a.can)).size===4)rows.push({v,r});
}
return rows;
}
const row=run().find(x=>x.v===1);
if(!row || String(row.r.map(x=>x.can))!=="64,66,80,81" ||
           String(row.r.map(x=>x.paths))!=="9,9,15,13")throw Error("selector");
function twice(P,Q){
 let s=0;for(let i=0;i<P.length;i++)for(let j=0;j<P.length;j++)
  s+=Math.abs(P[i]*P[j]-Q[i]*Q[j]);
 return s; // denominator 288 for probabilities with denominator 12
}
if(twice([3,6,3],[4,6,2])!==38||twice([5,7],[4,8])!==30)
 throw Error("likelihood");
```
