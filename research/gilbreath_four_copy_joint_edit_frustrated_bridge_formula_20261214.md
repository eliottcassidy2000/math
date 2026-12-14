# Four-copy joint edit costs come from frustrated bridges, never from adjacent strict majorities

This explains the 25,826 quarter-cut penalty in the [dyadic repeated-block joint decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/90d14022f92579d0ec932b456209e052cb5f962e/cards/marked-ray-escape/gilbreath-joint-edits-repeated-twisted-blocks.md) rather than just computing it again. Start with four repeats, allowing the same alternating twist in all four. Undo that twist on the four observed sign copies so the corrected column is one shared bit. Let \(a\) price a sign edit and \(b\) an induced gap edit.

An interior column has a strict majority or a balanced tie. On an internal edge between columns, the induced gap cost has a preferred XOR unless the observed four XORs split two and two. Cut at such tied edges. They contribute their fixed cost regardless of the repaired bits. The resulting path components containing neither endpoint will be called interior; handle the at most two endpoint components by the two-state decoder (which accounts for the pinned first sign and the physical seams).

## Exact interior reduction and formula

The sign cost above the local floor is \(a|4-2s_i|\) for moving off a strict majority at column \(i\), where \(s_i\) counts its ones, and zero at a balanced column. The edge cost above its floor is \(b|4-2d_i|\) for going against the preferred XOR, where \(d_i\) is the observed XOR count. Two facts explain all frustration:

1. If two adjacent columns both have strict majorities, their preferred XOR (when not tied) is exactly the XOR of those majorities. Each column has at most one minority bit, so after gauging by its majority the distance between them is at most two.
2. A balanced corridor has only weights \(4b\) on its uncut internal edges, since two 2-subsets have even XOR weight. If it bridges strict endpoints, each incident edge has weight \(2b\): a unanimous strict column would give a tied edge, while a 3–1 column makes the edge distance one or three. Eliminate the corridor to a single soft edge of cost \(2b\) for violating the XOR prescribed by its chain. An incompatible endpoint XOR can be repaired by violating exactly one incident edge, and no cheaper violation exists. Open balanced tails and all-balanced components cost no excess.

Gauge all remaining strict vertices so majority is zero. Every direct signed edge now prefers zero; a corridor may prefer one, in which case call it frustrated. Put \(F\) equal to the number of frustrated bridges and \(I\) equal to the maximum number of pairwise nonadjacent strict vertices with a frustrated bridge on both sides, summed over the interior components. For \(a\ge b\ge0\), the **exact** excess above the interior local floor is
\[
                    2bF-(4b-2a)_+I .
\]
The all-majority state costs \(2bF\). Any repair is a union of maximal intervals of flipped strict vertices. A single such interval changes only its boundary edges, saving at most \(4b\), and pays at least \(2a\) per flipped strict vertex. Thus any length at least two cannot improve the baseline when \(a\ge b\). An isolated flip can improve it exactly if it touches two frustrated bridges and \(a<2b\); the bridge incidences force its unary weight to be \(2a\). Its reward is \(4b-2a\). Choices must be nonadjacent, giving the formula, attained by greedily using alternating sites in each run of eligible vertices. Endpoint components are separate, so omitting them must not be represented as an exact global formula. For arbitrary \(a>0\), the same argument shows only intervals of length \(<2b/a\) can improve an interior majority baseline; weighted interval scheduling recovers their exact net gain.

## Million signs, four copies

At quarter cutoff \(B=2^{18}\), the \(2^{20}\) actual signs give \(95,270\) components. The no-twist case has \(F=14,312\) and \(I=1,399\) in the interior, with zero endpoint excess at equal prices. Thus the penalty is exactly \(2(14,312-1,399)=25,826\). The twist-one case has \(F=14,285,\ I=1,399\), also zero endpoint excess, giving \(25,772\). Most frustrated bridges cross just one balanced column: \(12,427\) of the \(14,312\) in twist zero. The longest contributing corridor there has six balanced sites. The penalty cannot arise from single edges between adjacent strict-majority votes; it is a structured conflict through uncommitted columns. This is a finite parity edit diagnostic, not a license to alter actual primes or a wall-height theorem.

### Replay of the counts

```js
const N=1<<20,B=N/4,L=17000000,bad=new Uint8Array(L>>1),c=new Uint8Array(N);
for(let p=3;p*p<L;p+=2)if(!bad[p>>1])for(let i=p*p;i<L;i+=2*p)bad[i>>1]=1;
let n=0;for(let p=3;n<N&&p<L;p+=2)if(!bad[p>>1])c[n++]=(p>>1)&1;
if(n!==N)throw Error("prime prefix");
const g=new Uint8Array(B);
for(let i=1;i<B;i++)for(let j=0;j<4;j++)g[i]+=c[j*B+i]^c[j*B+i-1];
for(let tau=0;tau<2;tau++){
 let s=new Uint8Array(B);for(let i=0;i<B;i++)for(let j=0;j<4;j++)s[i]+=c[j*B+i]^((j&1)*tau);
 let seam=0;for(let j=0;j<3;j++)seam+=c[j*B+B-1]^c[(j+1)*B]^c[0]^tau;
 let start=0,count=0,F=0,I=0,bdry=0;
 function visit(l,r){
   count++;
   if(l===0||r===B-1){
    let D=[Infinity,Infinity],base=0;
    for(let i=l;i<=r;i++){
     let E=[Infinity,Infinity];let C=y=>(y?4-s[i]:s[i])+(i===B-1?(y?3-seam:seam):0);
     base+=i===0?(c[0]?4-s[i]:s[i]):Math.min(s[i],4-s[i]);
     if(i===B-1)base+=Math.min(seam,3-seam);
     if(i===l){for(let y=0;y<2;y++)if(i!==0||y===c[0])E[y]=C(y);}
     else{base+=Math.min(g[i],4-g[i]);for(let y=0;y<2;y++)for(let x=0;x<2;x++)
       E[y]=Math.min(E[y],D[x]+C(y)+(x===y?g[i]:4-g[i]));}
     D=E;
    }
    bdry+=Math.min(...D)-base;
    return;
   }
   let prev=-1,parity=0,prevF=0,chosen=0;
   for(let i=l;i<=r;i++){
    if(i>l)parity^=Number(g[i]>2);
    if(s[i]===2)continue;
    if(prev>=0){
     let edgeF=parity^Number(s[prev]>2)^Number(s[i]>2);
     F+=edgeF;
     if(prevF&&edgeF&&!chosen){I++;chosen=1;}else chosen=0;
     prevF=edgeF;
    }
    prev=i;parity=0;
   }
 }
 for(let i=1;i<B;i++)if(g[i]===2){visit(start,i-1);start=i;}
 visit(start,B-1);
 const got=[count,F,I,bdry,2*(F-I)+bdry].join();
 if(got!==["95270,14312,1399,0,25826","95270,14285,1399,0,25772"][tau])throw Error(got);
 console.log(tau,got);
}
```

Archive transfers: [signed free-bit incidence](../05-knowledge/results/free_bits_signed_incidence_20261028/THEORY.md) distinguishes a changed vertex from its parity edge; [guarded Ferrers ternary slots](../05-knowledge/results/guarded_ternary_ferrers_decimal_metagraph_collatz_20261209.md) suggests treating a tied run as a reversible corridor with two ports; [square-sum K4 residue law](../05-knowledge/results/square_sum_k4_complete_two_adic_vertex_residue_law_20261211.md) suggests keeping the four aligned bits, rather than prematurely discarding their incidence in a majority vote.
