# Repairing the labelled Paley(7) torus after three flips: exact marked reads

**Finite exact.** The input is the complete labelled tournament, at arc distance at most three from an unknown labelled Paley(7) tournament. You can also query the **original** direction of selected arcs. This is not the separate [unsigned face-edit model](riemann-paley7-unsigned-torus-face-code.md), and no claim concerns recovering a hidden object from the unmarked topology alone.

At distance three from any fixed original, the 1,330 possible corruption masks produce 980 observations with one candidate original, 280 with two, and 70 with three. Thus the probabilities of one, two and three candidates under a uniform three-flip mask are 14/19, 4/19 and 1/19. At distance at most two the candidate is unique.

If you can choose arc reads **after** you see the corrupted board and use each preceding answer, two reads are necessary and sufficient in the worst case: distinguish three distinct binary strings by splitting off a singleton, then separate the possible remaining pair. If instead the same bank of distinct labeled arcs is fixed before seeing the board, the exact thresholds are:

| Guaranteed separation required on bank (h) | Minimum reads | Number of minimum banks |
|---:|---:|---:|
| 1 (no faulty reads) | 9 | 945 |
| 2 (one erasure) | 10 | 42 |
| 3 (one wrong answer, or two erasures) | 14 | 105 |
| 4 | 15 | 7 |
| 5 | 20 | 21 |
| 6 | 21 | 1 |

The 10-read witnesses can be the edges of a K_(2,5) or a K_5 within the seven labels. A 14-read witness is all but one edge of a K_6. These are orientation coordinates, not the triangle faces themselves.

## Why this is a graph hitting problem

[Gauss's six-flip distance theorem](gauss-paley7-torus-restoration-six-flip-distance.md) means every ambiguous pair of candidates differs in exactly six places, by the triangle inequality. Conversely any pair at distance six has a common three-flip observation: flip any three of their six discrepancies. Every such discrepancy graph is either a six-cycle or two vertex-disjoint triangles; every labelling of each shape occurs by relabelling a single witness. This accounts for 420+70=490 graphs, independent of the starting torus. A bank must hit *each* graph at least h times. Otherwise the two candidates can give indistinguishable reports, using e erasures and f wrong reports when h=1+e+2f. In the opposite direction that distance suffices for unique recovery within the observed list.

For each h mark every (7−h)-edge subset of each discrepancy graph and take upward closure by a Boolean subset transform on the 21 available arcs. An omitted set is forbidden precisely when it is marked after closure. Scan complementary read banks to get the exact minima. This is the same distinction between named marks and their coarse total used in the [Gilbreath probe bank](erdos-gilbreath-hamming-bank-minimum-raw-incidence.md), with six-cycle and two-triangle supports playing the role of the hostile witnesses.

## Replay
```js
const E=[];for(let a=0;a<7;a++)for(let b=a+1;b<7;b++)E.push([a,b]);const codes=new Set();function gen(a){if(a.length===7){codes.add(E.reduce((w,[i,j],k)=>w+([1,2,4].includes((a[j]-a[i]+7)%7)?1<<k:0),0));return}for(let x=0;x<7;x++)if(!a.includes(x))gen([...a,x]);}gen([]);const C=[...codes],o=C[0]; const P=new Uint8Array(1<<21);for(let i=1;i<P.length;i++)P[i]=P[i>>1]+(i&1);const H={};let amb=[];for(let a=0;a<21;a++)for(let b=a+1;b<21;b++)for(let c=b+1;c<21;c++){let m=o^(1<<a)^(1<<b)^(1<<c);let K=C.filter(w=>P[m^w]===3);H[K.length]=(H[K.length]??0)+1;if(K.length>1)amb.push([m,K]);}if(C.length!==240||String([H[1],H[2],H[3],Object.keys(H).length])!=="980,280,70,3")throw Error("radius three");const S=new Set();let states=new Map();for(let u=0;u<C.length;u++){for(let v=u+1;v<C.length;v++)if(P[C[u]^C[v]]===6)S.add(C[u]^C[v]);}if(S.size!==490)throw Error("support count");
const W=[...S],mask=(1<<21)-1;for(let h=1;h<=6;h++){const F=new Uint8Array(1<<21);for(let w of W){for(let q=w;q;q=(q-1)&w)if(P[q]===7-h)F[q]=1;}for(let i=1;i<=mask;i*=2)for(let b=0;b<=mask;b+=2*i)for(let j=b+i;j<b+2*i;j++)F[j]|=F[j-i];let best=22,count=0,one=0;for(let m=0;m<=mask;m++)if(!F[mask^m]){if(P[m]<best){best=P[m];count=0;one=m;}if(P[m]===best)count++;}if(best!==[9,10,14,15,20,21][h-1]||count!==[945,42,105,7,21,1][h-1])throw Error("bank");console.log({h,best,count,first:E.filter((_,i)=>one>>i&1)});}
```
