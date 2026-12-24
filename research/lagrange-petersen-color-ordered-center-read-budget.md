# Petersen coloring centers: six adaptive reads, ten fixed

Use the disjoint-pair model of Petersen on the two-subsets of {0,…,4}. By the [coloring classification](https://github.com/eliottcassidy2000/each-problem/commit/06cd9afbadc8b67aa3c9e326ff2acedcff7ecdde), a proper three-coloring consists of the size-four star at a, the size-three star at b after removing the edge ab, and the triangle on the other three labels. The unknown is the ordered pair (a,b); a query names one two-subset and returns its color. If the correspondence of colors to those roles is unknown, exactly six worst-case adaptive queries suffice, and every fixed bank needs all ten. If the correspondence is supplied, both budgets are four; the 15 optimal fixed banks are the K2,2 edge sets on four labels.

## Fixed lower bound with unknown colors

Compare (a,b)=(0,1) and (1,0), and interchange the star color names while keeping the triangle color. On every site other than 01 the physical color is unchanged. At 01 the two assignments differ. Relabeling shows every site is individually necessary for a fixed bank. A full coloring reads the ordered center roles by class size and incidence.

## Exact adaptive recursion and replay

A state consists of the rows consistent with the answers so far and the set of read sites. Give it cost zero whenever all its rows have the same ordered centers, even if the color assignment is not fixed. Otherwise take the minimum over unread sites of one plus the maximum child cost over nonempty answer buckets. This is exact by induction on unread sites: each deterministic first query picks one branch family, and future choices can depend only on that branch. A worst-case zero-error bound is not improved by allowing randomization.

By symmetry the first site may be 01, and in the unknown role case its answer may be named 0. Then a meeting second site 02 yields bucket sizes 16,12,12, with remaining costs 4,3,3. A disjoint second site 23 yields sizes 0,20,20, with nonempty costs 4,4. These are all second-query types, making the worst case exactly 2+4. If roles are supplied, remember they are not exchangeable: evaluate all first-query replies.

Reference pseudocode is executable JavaScript (call solve(false) and solve(true)):

    function solve(known){
      const V=[], P=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]], R=[];
      for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)V.push([a,b]);
      for(let a=0;a<5;a++)for(let b=0;b<5;b++)if(a!==b)
        for(const p of known?[P[0]]:P)
          R.push([5*a+b,V.map(v=>p[v.includes(a)?0:v.includes(b)?1:2])]);
      const memo=new Map;
      function opt(I,M){
        if(I.every(i=>R[i][0]===R[I[0]][0]))return 0;
        const key=M+'/'+I.join(','); if(memo.has(key))return memo.get(key);
        let best=11;
        for(let j=0;j<10;j++)if(!(M>>j&1)){
          const B=[[],[],[]]; for(const i of I) B[R[i][1][j]].push(i);
          if(B.some(b=>b.length===I.length))continue;
          best=Math.min(best,1+Math.max(...B.filter(b=>b.length).map(b=>opt(b,M|1<<j))));
        }
        memo.set(key,best); return best;
      }
      return opt(R.map((_,i)=>i),0);
    }

For the fixed-bank check enumerate the 1,024 subsets of sites, group the same rows by restricted color word, and require each group to have a unique ordered center pair. The known-role case has no size-three bank, and the size-four checks give 15 successes, all K2,2 banks (five choices of omitted label and three bipartitions). For example the four sites 02,03,12,13 suffice. This is an exact finite decision check on the Petersen coloring model, not a universal statement about Moore graph coloring.

The [Plasma sparse-input comparison](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/joint_digits.tex#L956-L999) similarly distinguishes a projected observation from the whole physical state: finite-time support cannot approximate full Haar in total variation even when tested cells converge. There is no Collatz implication here.
