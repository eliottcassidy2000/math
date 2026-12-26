# Root-link deletion lowers the joint observer counterexample from 19 to 14

The [order-19 doubly regular counterexample](https://github.com/eliottcassidy2000/math/commit/fc97681a6a694c6483a35200bc49382d98b893d6) used whole DRTs. The same [McKay order-15 catalog](https://users.cecs.anu.edu.au/~bdm/data/drtourn15.txt) yields a smaller witness even though both whole-board Hamilton counts agree.

**Root-link criterion.** For DRT T of order 4t+3, fix vertex r and divide remaining sites into O=N⁺(r), I=N⁻(r). On the deletion T−r, the named score of i is 2t+1−1[i∈I]. Its cyclic-triple pair count is t+1−1[{r,i,j} forms a cycle]. The removed triangle indicator is exactly the bipartite matrix O→I, zero on same-shore pairs. Therefore two rooted DRTs with isomorphic named-shore bipartite links yield identical named joint observers after root deletion.

The following exact instance uses the first McKay row with deleted root 2, and the second with root 12, zero-based. Relabel the second by the following map from first-row original labels to second-row original labels:
`[14,9,12,0,3,8,1,11,2,5,10,4,7,6,13]`.
After deleting original label 2 and compressing labels in increasing order, the two upper-triangular orientation words are

```
1111110000000110001111000101101011101010011101000100111010010111110100010110001011001010101
0111110000100110001110000101011011100010111101000001011110110001100101010111010011010110101
```

Every named score agrees, namely [6,6,7,6,6,7,7,7,6,7,6,6,7,7]. Every named triangle-pair count agrees (3 or 4, with the 3's exactly the removed root-link edges). Exact integer subset DP gives

H_A=24,785,661; H_B=24,793,755; gap 8,094.

Both boards are strong: any nontrivial SCC separation has a directed cut. If a source shore has size k<14, its average outdegree is (k−1)/2+14−k=(27−k)/2; since max score7, k≥13. A final shore of size≤1 then has average outdegree0, impossible since min score6. Hence no directed cut. This refutes global named scores+named pair-count Hamilton reconstruction at order fourteen, without any nonrigid flip assumption.

## Reproducible checks

```js
const words=[
"1111110000000110001111000101101011101010011101000100111010010111110100010110001011001010101",
"0111110000100110001110000101011011100010111101000001011110110001100101010111010011010110101"];
function board(s,n=14){let A=Array.from({length:n},()=>Array(n).fill(0)),z=0;
 if(s.length!==n*(n-1)/2)throw Error("length");
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){A[i][j]=+s[z++];A[j][i]=1-A[i][j]}return A}
function obs(A){let n=A.length,d=A.map(r=>r.reduce((a,b)=>a+b)),C=Array.from({length:n},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)if(A[i][j]===A[j][k]&&A[j][k]===A[k][i]){
 C[i][j]++;C[j][i]++;C[i][k]++;C[k][i]++;C[j][k]++;C[k][j]++;}
 return JSON.stringify([d,C]);}
function H(A){let n=A.length,N=1<<n,D=new Float64Array(N*n);for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
 for(let m=1;m<N;m++)for(let j=0;j<n;j++)if(m>>j&1){let v=D[m*n+j];if(v)for(let k=0;k<n;k++)if(!(m>>k&1)&&A[j][k]){
 let idx=(m|1<<k)*n+k;D[idx]+=v;if(!Number.isSafeInteger(D[idx]))throw Error("overflow");}}
 return D.slice((N-1)*n).reduce((a,b)=>a+b,0);}
let [A,B]=words.map(s=>board(s));if(obs(A)!==obs(B))throw Error("observer");console.log(H(A),H(B));
```

Additional restricted search: between the two fifteen-site catalog boards, 113 ordered root pairs have matching bipartite root links; 14 root pairs have differing deleted H. Enumerating 10,899 compatible link maps (row Gram backtracking plus matching columns) and then deleting one further matched label found no surviving observer equality at order 13 for this two-stage procedure. No claim of general minimality. The first order of any collision between nine and fourteen remains open here.

Archive mapping: [rooted Ferrers presentation](https://github.com/eliottcassidy2000/math/blob/cd83acf483b0e4a5a9ece8826f97a231713331b7/research/cauchy-crypto006-rooted-ferrers-tournament-homology.md) is exactly the root link; [named pair vs support observer](https://github.com/eliottcassidy2000/math/commit/47269bed86c8db3f25a08f04a8d051ff728c12f4) shows why the complete three-way fingerprint is stronger; [directed swap support](https://github.com/eliottcassidy2000/math/commit/fc97681a6a694c6483a35200bc49382d98b893d6) supplies the symmetric ambient boards. The deletion operation exposes differences in H while retaining all pair marginals.
