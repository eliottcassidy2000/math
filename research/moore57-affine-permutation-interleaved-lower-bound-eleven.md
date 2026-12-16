# Two affine-plane packet banks need at least eleven reads in the worst case

The [15-read interleaved tree](https://github.com/eliottcassidy2000/math/blob/01f8b56d71785adfb523bc628bc7fe63428f6446/research/moore57-affine-plane-interleaved-permutation-fifteen-reads.md) identifies an arbitrary residual permutation of the nine affine-plane points, when a query counts its entries between any named line or singleton on each shore. This raises the lower bound from ten to **eleven**, leaving an 11–15 interval. It concerns the abstract affine-bank readout, not occurrence of these banks in Moore-57.

A singleton-to-singleton first query has a 322,560-element branch, greater than 4^9, so nine more reads cannot finish it. A mixed first query (line to singleton, or vice versa) has a branch with 241,920 permutations. A subsequent binary query leaves at least half. For a subsequent line-to-line query the total number of permutations, even without conditioning, giving 2 or 3 is only
```
9! · [binom(3,2)binom(6,1) + binom(3,3)] / binom(9,3)
 = 82,080.
```
At least 159,840 permutations in the mixed-query branch remain across just answers 0 and 1, so the adversary keeps at least 79,920. Both bounds exceed 4^8.

## After a line-to-line first query

Take the answer 1 branch, of size 194,400. A binary second query again leaves at least half. For a second line on either side, its intersection with the corresponding first line has size 0, 1, or 3. These two intersection sizes are enough to count the responses, by symmetry of unrestricted permutations with their domain and target marked sets. Up to exchanging the two shores, the answer counts for the second query are:
```
intersection sizes       0       1       2      3
0,0                  44712  106920   40824   1944
0,1                  47520  101952   42336   2592
0,3                  38880  116640   38880      0
1,1                  45312  105888   41088   2112
1,3                  51840   95040   43200   4320
3,3                      0  194400       0      0
```
The adversary can retain at least 95,040 permutations after that query. This exceeds 4^8 as well. Thus no ten-read adaptive tree suffices, even if we unrealistically grant four equally useful answers in every remaining query.

## Exact small table computation

Partition the source points into the four membership classes for the two source lines, and the target into the analogous four classes. For intersection size x the class sizes in order both, first only, second only, neither are (x,3−x,3−x,3+x). For a nonnegative integer transfer matrix (b_{ij}) with those row and column sums, the permutation multiplicity is ((\prod_i r_i!)(\prod_j c_j!)/\prod_{ij}b_{ij}!). Keep only transfer matrices whose upper-left sum on the first-line membership rows and columns is 1. Bucket by the analogous sum on second-line membership. The program below computes each row of the table without enumerating a decision tree.

```js
const fact=[1];for(let i=1;i<=9;i++)fact.push(fact[i-1]*i);
const sizes=x=>[x,3-x,3-x,3+x];
function counts(x,y){
 const R=sizes(x), C=sizes(y), B=Array(16).fill(0), out=[0,0,0,0];
 const mul=a=>a.reduce((u,v)=>u*fact[v],1);
 const num=mul(R)*mul(C);
 function rec(k,d){
  if(k===16){
   let a=0,b=0;
   for(const i of [0,1])for(const j of [0,1])a+=B[4*i+j];
   for(const i of [0,2])for(const j of [0,2])b+=B[4*i+j];
   if(a===1)out[b]+=num/d;
   return;
  }
  const i=k>>2,j=k&3;
  for(let v=0;v<=Math.min(R[i],C[j]);v++){
   if((i===3&&v!==C[j])||(j===3&&v!==R[i]))continue;
   R[i]-=v; C[j]-=v; B[k]=v;
   rec(k+1,d*fact[v]); R[i]+=v; C[j]+=v;
  }
 }
 rec(0,1);return out;
}
const cases=[[0,0],[0,1],[0,3],[1,1],[1,3],[3,3]];
const answers=cases.map(([x,y])=>counts(x,y));
if(answers.some(a=>a.reduce((x,y)=>x+y,0)!==194400))throw Error("branch size");
if(Math.min(...answers.map(a=>Math.max(...a)))!==95040)throw Error("minimax");
```
