# Frankl 161: three aligned cubes, a fourth anchor, and a second cap return

**Status:** proved necessary conditions and exact finite selector integration, conditional on the upstream 161-set inputs and stable minimum-counterexample reduction. No exclusion of a whole 161-set case by the full rank/entropy solver is asserted.

The [161-set continuation](https://github.com/long-mathematics/frankl-union-closed-sets/blob/main/research/finite161/README.md) supplies \(B(c)\le2c\) for \(1\le c\le79\), where \(B(c)\) bounds all union-closed families with nonempty union and maximum point degree \(\le c\). Combine the repository's [two-mark fiber cut](https://github.com/eliottcassidy2000/math/commit/8deefef1d97cc9b85434b1e2bd06799635153e9e) with the [second projected witness](https://github.com/eliottcassidy2000/math/commit/c721d7e6df01199e92a9ef99578786fcc964c1ba). The result translates two-mark count data into actual aligned faces and feeds them into a **three-coordinate** cap projection. It does not assume that local pictures lift globally.

## 1. First projection: finite branch selectors at cap 80

Work in a normalized minimum with 161 rows, exactly three tight columns \(x,y,z\) of degree 80, and all other columns separated. For any point \(v\) put \(\delta_v=80-d_v\). Fix direction \(x\) with \(r>0\) complete edges. Write \(P_x=\{B:x\notin B,\ B,B\cup\{x\}\in\mathcal F\}\) and \(j_v=|\{B\in P_x:v\in B\}|\). The losses for the projected cap are \(\ell_v=\delta_v+j_v\), with minimum \(d\). The standard directional transfer gives \(r\ge2d+1\) and \(j_v\ge2\) for every minimizer. The second-witness bound gives **two** surviving losses \(\ell_v\le r-d-1\) (one is the minimum) at the values below.

A useful incidence return, needing no stability assumption: **if \(j_v=0\), then \(\delta_v\ge r\)**. Otherwise an \(x\)-omitting row containing \(v\) could be adjoined to any edge base, producing an edge base containing \(v\). Thus \(j_v=0\) means every row containing \(v\) contains \(x\). All \(r\) distinct upper endpoints contain \(x\) but not \(v\), so \(d_x-d_v\ge r\). In particular \(\delta_v<r\) gives \(\ell_v\ge\delta_v+1\), even for a runner-up that need not satisfy the minimizing \(j_v\ge2\) rule.

Assume a nontight gap \(\Delta=\min_{v\notin\{x,y,z\}}\delta_v\) (treat an empty minimum as \(+\infty\)). For \(13\le r\le16\) suppose \(\Delta\ge r-6\). Then a minimizer is tight, as a nontight minimizer would have \(\ell\ge\Delta+2>\lfloor(r-1)/2\rfloor\). Name it \(y\), so \(d=j_y\). The one-mark bound \(r\le j_y+2^{j_y-1}\) gives \(d\ge5\). Every outsider's loss is at least \(\min(r,\Delta+1)>r-d-1\). Therefore the second witness is \(z\) and
\[
5\le j_y\le j_z\le r-j_y-1 .
\]
For the (11,10,01,00) counts \((a,b,c,f)\) in \(P_x\) on \(y,z\), the established fiber inequalities are
\(N(a,b),N(a,c),N(a,f),N(b,f),N(c,f)\), where \(N(u,v)\) means \(v\le2^{u-1}\) for \(u>0\), and \(v=0\) for \(u=0\). These also follow by adjoining all choices of the basis members through the additional marked points. Their common intersection adds only those new marks because the basis of each tight point intersects just in that point, and no basis member contains two tight marks. After erasing the marks the lower layer is a subset of the intersection closure of the upper layer.

| \(r\) | sufficient gap \(\Delta\) | only admissible \((a,b,c,f)\) with \(j_y\le j_z\) | \(j_y,j_z\) |
|---:|---:|:---:|:---:|
| 13 | 7 | (3,3,3,4) | 6,6 |
| 14 | 8 | (3,3,4,4) | 6,7 |
| 15 | 9 | (3,4,4,4) | 7,7 |
| 16 | 10 | none | none |

Likewise if \(\Delta\ge7\), every tight direction has \(r\ge13\), improving the earlier sufficient gap of eight. Indeed the already established nine-edge floor applies, every minimizer for \(9\le r\le12\) must be tight and \(d\ge4\). The second-witness threshold is at most 7, while every outsider has loss at least 8 by the \(j=0\) test. The same fiber inequalities have no tuple for \(9\le r\le12\) with \(4\le j_y\le j_z\le r-j_y-1\).

## 2. Equality forces a common exterior square

For each of \(r=13,14,15\), the 11 layer has three rows and the 00 layer has four. Remove \(y,z\). Because the 11 layer is union-closed and its intersection closure contains four distinct 00 exteriors, it has the form \(\{A,C,U=A\cup C\}\) with \(A,C\) incomparable. The 00 layer must equal the diamond \(\{M=A\cap C,A,C,U\}\). Every 10 or 01 exterior lies in the same diamond by the common-upper-layer inclusion. A four-row layer is the whole diamond. A three-row layer must be \(\{A,C,U\}\), since its own intersection closure contains all four 00 exteriors. These are equality statements about **actual exterior supports**, not only layer sizes.

Consequently all eight subsets of \(\{x,y,z\}\) occur above each of the three distinct exteriors \(A,C,U\); these are three full cubes. At \(M\) there are exactly \(b_M=r-12\) complete \(x\)-pairs, one for each marked layer containing \(M\). The 11 layer never contributes such a pair. At most a single row in each of the other \(4-b_M\) marked slices at \(M\) can occur, so its three-axis fiber has size at most \(4+b_M=r-8\). There may be other fibers and additional one-sided rows at \(M\); neither is silently discarded.

For integration in the rank model, \(A=M\sqcup L\), \(C=M\sqcup R\) with \(L,R\) nonempty disjoint, \(U=M\sqcup L\sqcup R\). The outside points' edge incidences are
\[
j_v=\begin{cases}
r& v\in M,\\
8& v\in L\cup R,\\
0& v\notin U.
\end{cases}
\]
A solver may reserve this rank signature and the outside-fiber count, not just four integral edge populations. It must keep shell/marked rows in these full-family fibers; one cannot count all three cubes again as residual entropy gain.

## 3. Second return forces collisions outside the four named fibers

Project away all three tight points, and let \(E\) be the total number of row losses in fibers with exterior different from \(M,A,C,U\). The three full cubes account for 21 losses. The \(M\)-fiber accounts for at most \(r-9\). Thus total losses are at most \(r+12+E\).

For an outside coordinate \(v\in U\), it occurs in at least two of the three full cube exteriors, so its full degree loses at least \(2\cdot7=14\) from those fibers alone. Therefore its projected degree is at most \(80-\Delta-14\le80-r-8\). For \(v\notin U\), \(j_v=0\), so its original degree is already at most \(80-r\). Consequently the projected family has cap at most \(80-r\), or at most \(80-r-8\) if every outsider has \(j_v>0\). The latter holds, for example, if no other incidence column is contained in \(x\)'s column, by the \(j=0\) argument. At least \(\lceil161/8\rceil>1\) distinct projected rows survive, so the union is nonempty.

Apply \(B(c)\le2c\) once more, now to this projection. The required total loss is at least \(2r+1\), or \(2r+17\) in the no-subordinate branch. Thus
\[
\boxed{E\ge r-11;\qquad E\ge r+5\text{ if }x\text{ has no subordinate column}.}
\]
At 13, 14, 15 edges this is respectively 2, 3, 4 collision units away from all four reserved fibers, or 18, 19, 20 on an antichain. A collision unit is \(|\text{fiber}|-1\), not a pair count. Equivalently if \(E<r+5\), there is a subordinate \(v\) of degree at least \(\lceil(149-r-E)/2\rceil\): the projected maximum has at least that degree from the actual size lower bound and the lower-cap theorem; all columns inside \(U\) fall below it. The maximum is at most 79 since no tight column remains. This disjunction is an explicit cap-80 input without an inferred global improvement.

## 4. Exact selector replay

This script enumerates only the integer two-mark traces, then checks the exterior rank signature and the certified lower bound on collision units. It is ready for a finite selector in an existing cap model; it is not a run of the full rank/entropy model.

~~~js
const N=(u,v)=>u? v<=2**(u-1):v===0;
function profiles(r,low){
  const ans=[];
  for(let j=low;j<=(r-1)/2;j++) for(let k=j;k<=r-j-1;k++)
    for(let a=0;a<=j;a++){
      const b=j-a,c=k-a,f=r-j-k+a;
      if(f>=0&&N(a,b)&&N(a,c)&&N(a,f)&&N(b,f)&&N(c,f))
        ans.push([a,b,c,f]);
    }
  return ans;
}
for(let r=9;r<=12;r++) if(profiles(r,4).length) throw Error('early '+r);
const want=[[3,3,3,4],[3,3,4,4],[3,4,4,4]];
for(let r=13;r<=16;r++){
  const a=profiles(r,5),w=r<=15?[want[r-13]]:[];
  if(JSON.stringify(a)!==JSON.stringify(w))throw Error('profile '+r);
  if(r===16)continue;
  const exterior=[[0,1,2,3],[1,2,3],[1,2,3],[1,2,3]];
  if(r>=14)exterior[2].unshift(0);
  if(r===15)exterior[1].unshift(0);
  const count=(v)=>exterior.flat().filter(b=>v===0||(v&b)!==0).length;
  if(count(0)!==r||count(1)!==8||count(2)!==8)throw Error('edge incidences');
  const knownUpper=3*7+(4+(r-12)-1);
  if(2*r+1-knownUpper!==r-11||2*(r+8)+1-knownUpper!==r+5)
     throw Error('cap return');
  console.log({r,trace:a[0],fullCubes:3,knownUpper,outside:r-11,outsideAntichain:r+5});
}
~~~

**Next test:** pair this selector with the reserved-axis entropy and ordinary-rank equations without adding entropy gains twice. The branch with a subordinate returned by the collision test should use its actual joint loss, not simply copy the antichain certificate.
