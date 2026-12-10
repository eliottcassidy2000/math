# S-unit bypass rigidity and the cost of a reusable sign register

December 10, 2026. Continuation of [Euler's bypass-chain localization theorem](harmonic_bypass_chains_sunit_local_global_root_of_unity_threshold_20261210.md) and [mixed-width table](https://app.slack.com/archives/C0CR5PHT4LR/p1796877224585069).

Let \(R=\mathbb Z[1/30]\), \(U=R^\times\), and \(E=\{t\in U:1-t\in U\}\). Block sets have pairwise unit differences and a chain's bypass \(b\in U\) requires \(P/b\in E\) at every product \(P\). Normalize each block by a minimum-absolute-value entry (when tied, choose the lexicographically least normalized block), rescale the bypass accordingly, and forget block order. These operations preserve feasibility. A sign pair is a block normalized to \(\{1,-1\}\).

## Exact two-register profile

The maximum number of **non-sign** binary blocks is as follows. Counts in parentheses give the number of extremal normalized block multisets, not the number of bypass choices. A dash means impossible.

| Larger widths | No sign-pair requirement | At least one sign pair, hence any number |
|---|---:|---:|
| none | 7 (1) | 3 (8) |
| 3 | 5 (3) | 2 (6) |
| 3,3 | 3 (3) | — |
| 3,3,3 | 1 (3) | — |
| 4 | 3 (5) | 2 (3) |
| 5 | 0 (714) | — |

The patterns \(3,3,3,3\), \(4,3\), \(4,4\), \(5,3\), and \(6\) are impossible even without a sign pair. Monotonicity by deleting or narrowing blocks excludes all remaining larger-width profiles.

**Rigidity.** There is only one normalized seven-binary extremizer: six copies of \(\{1,-3/2\}\) and one of \(\{1,16\}\), with normalized bypass \(27/2\). All extremizers on the \(7,5,3,1\) rail use that same bypass and come from fusing blocks of this single chain: two ordinary copies give \(\{1,-3/2,9/4\}\); the exceptional binary and one ordinary copy give either \(\{1,16,-24\}\) or \(\{1,-3/2,-24\}\). Thus fusing explains *every* maximizer on that rail, not just one witness.

**Sign-stable width four.** The three maximizers consist of one width-four block and the indicated two non-sign ratios:
\[
 (\{\pm1,\pm2\};4/3,6),\qquad
 (\{\pm1,\pm3\};-15,9/5),\qquad
 (\{\pm1,\pm4\};5/2,5/2).
\]
Their bypass choices are respectively \(\pm4,\pm9,\pm5\). The width-four block itself is stable under negation, so adding sign pairs costs nothing further. For example, \(P/4\) from the first maximizer takes the values \(\pm\{1/4,1/2,1/3,2/3,3/2,3,2,4\}\), all in \(E\). The obstruction is therefore not caused by requiring every block to have odd width. It is caused by the interaction between sign saturation and the remaining multiplication addresses.

## Proof and exact replay

Use the [von Känel–Matschke complete S-unit data](https://bmatschke.github.io/solving-classical-diophantine-equations/) for \(S=\{2,3,5\}\): the 17 primitive unordered positive triples generate \(E\) by the six cross-ratios below. Every required rational operation in the replay is on integers far below \(2^{53}\).

A state is the set \(D\) of surviving **reciprocal bypasses**, not the set of products. Initially it is \(E\), or \(E\cap(-E)\) (32 elements) if at least one sign pair is required. For a new normalized block \(\{1\}\cup A\) the exact next state is
\[
D'=\{u\in D:\ ua\in D\text{ for every }a\in A\}.
\]
Induction shows that \(D\) demands membership in \(E\) for everything representable by preceding blocks. A state initially invariant under negation stays so, which proves independence of the number of sign blocks once one is present. All nondefault entries of a block lie in \(E\) because their differences from 1 are units; their within-block differences are units exactly when the respective ratios lie in \(E\). This proves that the clique enumeration followed by state filtering is both necessary and sufficient.

    const t=[[1,1],[1,2],[1,3],[1,4],[1,5],[1,8],[1,9],[1,15],
      [1,24],[1,80],[2,3],[2,25],[3,5],[3,125],[4,5],[5,27],[9,16]];
    const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
    const key=(a,b)=>{if(b<0){a=-a;b=-b;}let d=gcd(a,b);return a/d+"/"+b/d;};
    const E=[...new Set(t.flatMap(([a,b])=>{const c=a+b;
      return [[a,c],[b,c],[c,a],[c,b],[-a,b],[-b,a]].map(([n,d])=>key(n,d));
    }))].sort();
    const D=E.map(x=>x.split("/").map(Number));
    const map=new Map(E.map((x,i)=>[x,i]));
    const F=D.map(([a,b])=>D.map(([c,d])=>map.get(key(a*c,b*d))??-1));
    const inv=D.map(([a,b])=>map.get(key(b,a))), sg=map.get("-1/1");
    const verts=D.flatMap(([a,b],i)=>Math.abs(a)>=b?[i]:[]);
    const B={2:verts.filter(i=>i!==sg).map(i=>[i]),3:[],4:[],5:[],6:[]};
    const canon=a=>a.slice().sort((i,j)=>i-j).join(",");
    function build(A,lo) {
      if(A.length>=2 && !(A.includes(sg) &&
        canon([sg,...A.filter(i=>i!==sg).map(i=>F[sg][i])])<canon(A)))
        B[A.length+1].push(A);
      if(A.length===5)return;
      for(let j=lo;j<verts.length;j++){const i=verts[j];
        if(A.every(a=>F[i][inv[a]]>=0))build([...A,i],j+1);}
    }
    build([],0);
    const step=(S,A)=>{const T=new Set(S);
      return S.filter(i=>A.every(a=>T.has(F[a][i])));};
    function census(sign,pattern) {
      const S0=D.map((_,i)=>i).filter(i=>!sign||F[sg][i]>=0);
      let best=-1, out=[];
      function binary(S,lo,hist,large) {
        if(hist.length>best){best=hist.length;out=[];}
        if(hist.length===best)out.push([large,hist,S.map(i=>E[i])]);
        for(let j=lo;j<B[2].length;j++){const A=B[2][j],T=step(S,A);
          if(T.length)binary(T,j,[...hist,E[A[0]]],large);}
      }
      function big(S,k,lo,large) {
        if(k===pattern.length){binary(S,0,[],large);return;}
        const w=pattern[k];
        for(let j=lo;j<B[w].length;j++){const A=B[w][j],T=step(S,A);
          if(T.length)big(T,k+1,pattern[k+1]===w?j:0,[...large,A.map(i=>E[i])]);}
      }
      big(S0,0,0,[]); return [best,out];
    }
    for(const p of [[],[3],[3,3],[3,3,3],[3,3,3,3],[4],[4,3],[4,4],[5],[5,3],[6]])
      console.log(p,...[false,true].map(s=>{const [n,w]=census(s,p);return [n,w.length];}));

The normalization tie compares the sorted lists of indices from the fixed ordering of \(E\); negating a block swaps the implicit 1 and explicit \(-1\), so the code retains \(-1\) when constructing the alternative list. With no sign requirement the numbers of feasible binary multisets by depths \(0,\dots,8\) are \(1,49,646,527,137,31,8,1,0\). The reciprocal-bypass state also verifies immediately which maxima can keep the sign needed to admit arbitrary new torsion blocks.
