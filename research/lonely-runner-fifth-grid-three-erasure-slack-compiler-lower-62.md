# Three erasures need at least 62 fixed times at 35/512

**Later same-session bound:** [Euler's exact certificate](https://github.com/eliottcassidy2000/math/blob/1de1429984cd03756d4fdfdc11c8d0fc93976a8b/research/lonely-runner-fifth-grid-three-erasure-certificate/README.md) excludes 62 as well; the current bracket is **63–64**. This note records the separate small-slack compiler proof excluding 61.

The sharp normalized fifth-grid bank for three erased sign pairs lies in **62–64** by the independent argument below. This extends the [first overlap-credit continuation](https://github.com/eliottcassidy2000/math/blob/e2d8f5e402ce3676e90817a9679e99fdaf18c660/research/lonely-runner-fifth-grid-four-erasure-exact-72-three-erasure-lower-61.md), which excluded 60 reads, by excluding 61. The upper witness is [Heraclitus's 64-read bank](https://github.com/eliottcassidy2000/math/blob/eb69999dfc1ae80a25bce67dd24f8724ae97b00c/research/heraclitus-fifth-grid-two-erasure-optimum-sixty-two.md). Nothing changes in the sharp margin 35/512 or in scope.

## General budget compiler

The overlap certificate has 25 named constraints and gives a lower bound of 59 including the 20 forced names. At a budget of 61, the total integer surplus in its identity is at most 2. A mode consists of:
* a set of outside points to buy (each costs 1);
* a set of overlap points to omit (point weight w costs w−1);
* a nonnegative excess per named constraint (each unit costs 1).

The first two lists are squarefree; the third is a multiset. These are different physical actions and cannot be merged even if their source indices coincide. Enumerating the modes in nondecreasing atom index means every exact budget state occurs once and no over-budget case is accidentally considered. In general a mode recursion can use remaining slack as a strictly decreasing counter. After the mode is fixed, the inner search branches on an unassigned name, so its remaining cardinality also decreases. This is the concrete termination certificate, separately from the self-referential description of the recursive compiler. Here all **1,979** modes close in **7,777** nodes and no mode aborts.

In terms of the [gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), the read is an exact shared-support resource, not an independent allowance at each occurrence. The same joint-accounting move shows up in the [Gilbreath wheel shadow surplus](https://github.com/eliottcassidy2000/math/blob/23701cc2fe947ab11f8b168e3f2cea5a05d07edb/research/gilbreath-thirteen-wheel-capacity-196-joint-shadow-surplus.md) and the [mandatory shared edges in the Schläfli strip](https://github.com/eliottcassidy2000/math/blob/b22348a81224148955dcaf12e535776fbb1dbbd2/research/erdos600-order62-size30-all-pages-closed.md). This is a finite fixed-read lower bound, not an open prime-gate clearance.

## Exact replay patch

Use the same source-pinned script as in the previous continuation. Change the board filter to `x[0]===35`. In the source's `one` routine replace its block starting `const modes=[[H,O,-1]];` and ending just before `return {base,nodes,modes:` by:

```js
 const atom=[];
 for(let z=O;z;z&=z-1n)atom.push([z&-z,0n,-1,1]);
 for(let z=H;z;z&=z-1n){const v=z&-z,w=B.filter(([b])=>b&v).length-1;if(w<=2)atom.push([0n,v,-1,w]);}
 for(let j=0;j<B.length;j++)atom.push([0n,0n,j,1]);
 const modes=[[]];
 for(let i=0;i<atom.length;i++){
  modes.push([atom[i]]);
  for(let j=i;j<atom.length;j++)if(atom[i][3]+atom[j][3]<=2&&(i!==j||atom[i][2]>=0))modes.push([atom[i],atom[j]]);
 }
 for(const L of modes){let U=H,X=O;
 for(const [u,x,j]of L){U=(U|u)&~x;X=(X|x)&~u;if(j>=0)B[j][1]++;}
 const old=nodes;go(U,X);counters.push(nodes-old);
 for(const [u,x,j]of L)if(j>=0)B[j][1]--;
 if(ans||abort)break;
 }
```

The single output should be `n=35, base=59, nodes=7777, modes=processed=1979, answer="0", abort=false, upper=64`. The source retains the provenance checks on the overlaps and checks the upper bank on all actual masks.
