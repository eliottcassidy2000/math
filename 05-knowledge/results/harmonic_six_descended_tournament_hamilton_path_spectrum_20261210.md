# Exact Hamiltonian-path spectrum of the six-mark descended tournaments

December 10, 2026. Combine the [tournament-mark descent count](harmonic_petersen_tournament_mark_descent_stronger_than_orientation_20261210.md) with [Euler's strong-flow refinement](https://app.slack.com/archives/C0CR977JZQ9). The Chan–Pak path count gives a further exact probe: it separates the two kinds of strong six-mark return that passed the same orientation test.

For the full Klein center model over \(\mathbb F_2\), the 4,176 geometric six-mark classes equipped with a descending tournament have the following Hamiltonian-path counts. The Lagrangian subset retains 2,112 of those classes.

| Hamiltonian paths | Full Klein classes | Lagrangian classes | Strong? |
|---:|---:|---:|---|
| 3 | 960 | 480 | no |
| 9 | 240 | 120 | no |
| 15 | 1776 | 912 | no |
| 27 | 480 | 240 | yes |
| 33 | 480 | 240 | yes |
| 45 | 240 | 120 | yes |

Thus the 1,200 strong full Klein classes support **exactly 27, 33, 45** paths. This is a deliberately restricted descent spectrum, not a solution of the general Chan–Pak conjecture. Counts 7 and 21 do not arise here; the latter is not ruled out merely by the symmetry divisibility test.

## Local return types and the incidence weight

For a fixed return permutation \(\sigma\), choose independently the orientation of each unordered-pair orbit and transport it by \(\sigma\). The three occurring six-mark types give:

| Return type | Independent pair orbits | Local orientation multiplicities by path count | Strong multiplicities |
|---|---:|---|---|
| \(5+1\) | 3 | \(15:8\) | none |
| \(3+3\) | 5 | \(9:8,\ 45:24\) | \(45:24\) |
| \(3+1+1+1\) | 7 | \(3:48,\ 9:8,\ 15:24,\ 27:24,\ 33:24\) | \(27:24,\ 33:24\) |

For the last type, collapse the three-cycle to one vertex to get a four-block tournament. A strong orientation occurs precisely when the block tournament is strong. The \(27\)-path case is exactly when the three singleton blocks form a directed triangle, and the \(33\)-path case when they are transitive. Thus the path test reads the *configuration of the remaining three viewpoints*, not just the existence of a strong flow.

The numbers of unordered descent classes of the three types are \(162,10,20\) in the full model and \(84,5,10\) in the Lagrangian model. For a direct replay use the contributing twists \(3\cdot2,4,5\), with respective weights \((2,3,7)\) or \((1,2,3)\); the numbers of closed points of degrees \(1,3,5\) in the punctured line are respectively \((2,1,6),(3,2,6),(3,2,4)\). Choose the \(5+1\), \(3+3\), or \(3+1+1+1\) orbit pattern. For six marks a possible pentagonal stabilizer would force the odd return pattern containing a four-cycle, so no additional quotient by a mark stabilizer is needed in the three allowed types. Multiply these counts by the local orientation multiplicities.

As a general arithmetic check, a tournament automorphism group acts *freely* on directed Hamiltonian paths: fixing a directed Hamiltonian path means fixing each successive vertex. Hence the order of a descended Frobenius action divides the path count. This forces 5 to divide the \(5+1\) entries and 3 to divide those of the other two types, but does not predict the finer distinction \(27,33,45\).

## Small exact local replay

    function local(parts) {
      const n=parts.reduce((a,b)=>a+b,0), s=[];
      for(let off=0,j=0;j<parts.length;off+=parts[j++])
        for(let i=0;i<parts[j];i++)s.push(off+(i+1)%parts[j]);
      const seen=new Set(), C=[];
      const key=(a,b)=>n*Math.min(a,b)+Math.max(a,b);
      for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
        let a=i,b=j,L=[];
        while(!seen.has(key(a,b))){L.push([a,b]);seen.add(key(a,b));[a,b]=[s[a],s[b]];}
        if(L.length)C.push(L);
      }
      const total={},strong={},singletonTriangle={};
      for(let mask=0;mask<(1<<C.length);mask++){
        const out=Array(n).fill(0);
        C.forEach((L,j)=>{for(let [a,b] of L){
          if((mask>>j)&1)[a,b]=[b,a];out[a]|=1<<b;
        }});
        const full=(1<<n)-1, idx=b=>31-Math.clz32(b);
        let h=0;
        function path(u,S){
          if(!S){h++;return;}
          for(let L=S&out[u];L;L&=L-1){let b=L&-L;path(idx(b),S^b);}
        }
        for(let u=0;u<n;u++)path(u,full^(1<<u));
        total[h]=(total[h]??0)+1;
        const yes=out.every((_,u)=>{let S=1<<u,R=S;
          while(R){let b=R&-R;R-=b;let t=out[idx(b)]&~S;S|=t;R|=t;}
          return S===full;
        });
        if(yes){strong[h]=(strong[h]??0)+1;
          if(parts.length===4){
            const tri=[3,4,5].every(v=>[3,4,5].filter(u=>out[v]&(1<<u)).length===1);
            singletonTriangle[h+":"+tri]=(singletonTriangle[h+":"+tri]??0)+1;
          }
        }
      }
      return {total,strong,singletonTriangle};
    }
    for(const parts of [[5,1],[3,3],[3,1,1,1]])console.log(local(parts));

All calculations here are finite graph counts on the specified geometric descent layer.
