# Three AND-wired Fano coordinates require exactly twelve probes

The [two-coordinate result](https://github.com/eliottcassidy2000/math/blob/3a369c6d04722144aa3e65c51f89c98f6c51a76c/research/frobenius-probe-fibers-gram-and-fractal-tensor-budgets.md) gives optimum six and the general recursive lower bound ceil(7τ/4). At depth three that bound predicts at least eleven; the exact optimum is **twelve**.

Let N be the 7-by-7 binary dot-product incidence on the nonzero vectors of F₂³, viewed over the rationals when multiplying count vectors. Its inverse is Nᵀ/2−J/4. Any depth-two bank of six has, in either coordinate, multiplicities w with Nw≥3·1. Write z=Nw−3·1. This vector is nonnegative and sums to 3, so w=Nᵀz/2. For w to be integral, the mod-two sum of the z-marked input vectors must be zero. A single label with multiplicity three cannot do it; neither can a double and a singleton. Thus z marks three distinct labels summing to zero. Such labels are a Fano line, and a probe detects either zero or two of them. Therefore w has six entries one and one entry zero. **Every optimal six-probe bank uses six distinct labels in each coordinate.**

Now suppose an eleven-probe depth-three bank exists. Each first-coordinate input sees at least six suffix probes, by depth-two optimality. The seven cover counts sum to 44, giving total excess 2. In particular there are at most two excess rows. In fact there is **exactly one**: putting z=Nw−6·1 gives w=1+Nᵀz/2. The case of two distinct excess rows would give a nonintegral entry, since two distinct nonzero labels differ on at least one dot product. Hence six first-coordinate inputs have exactly six live suffix probes, with distinct second-coordinate labels.

Any two probes that share a second-coordinate label have at least two common detections in the first coordinate: equal first labels give four, distinct first labels give two. Only one first-coordinate row has excess, so one of these common detections is in a six-probe row, contradicting that row's distinct suffix labels. Thus all eleven second-coordinate labels would have to be distinct in an alphabet of seven. This excludes eleven and proves the lower bound.

The following direct check verifies a twelve-probe bank. The gap comes from an integral incidence condition plus the rigidity of the optimal previous-scale banks, rather than multiplication of independent cover numbers. This is a result for the finite AND-wired model, not for geometric subdivision or global descent.

```js
const bank=[[6,3,5],[2,2,3],[3,2,6],[3,5,4],[2,1,6],[1,7,7],[4,5,3],[7,7,2],[4,1,4],[7,4,7],[5,6,1],[1,4,2]];
const dot=(a,b)=>((a&b)^((a&b)>>1)^((a&b)>>2))&1;
for(let x=1;x<8;x++)for(let y=1;y<8;y++)for(let z=1;z<8;z++)
 if(!bank.some(([a,b,c])=>dot(a,x)&&dot(b,y)&&dot(c,z)))throw Error([x,y,z]);
```
