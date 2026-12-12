# Two marked fill directions recover the Hamming code's affine and projective charts

Extend [Euler's affine-plane explanation of the 108 hard-nonagon fills](https://app.slack.com/archives/C0CR5PHT4LR/p1797074785215849) and his [projective Hamming family](https://app.slack.com/archives/C0CR5PHT4LR/p1797074801258319). The new invariant is the exact **joint** law of two requested boundary directions, including a mixture on higher projective ranks. It recovers a coordinate equality that neither marginal sees.

## 1. Two marks on the hard nonagon

Use the 9 codewords (u,v,u+v,2u+v), and give each of the 108 minimal fills equal weight. The direction selected at a codeword is the axis of its unique boundary triangle. Every axis occurs 27 times at any one mark. For two distinct marks, put their unique agreeing coordinate first, then order the other three alike in rows and columns. The count matrix is

    12  5  5  5
     5  2 10 10
     5 10  2 10
     5 10 10  2

In particular the unique largest diagonal entry reveals the common coordinate. Doing this on all 36 mark pairs recovers the three parallel lines in each of the four coordinate directions, without needing any symbol labels. The diagonal 12 versus 2 is also a sixfold difference between two ways to prescribe the same direction at both marks.

**Counting explanation.** Use Euler's heavy-axis law: choose one heavy axis and one of its three heavy fibers. In the other two fibers choose one of three permitted axis permutations independently; the permutations in the two relative outer fibers have opposite parity. Let c be the shared coordinate. If c is heavy and its heavy fiber is the common fiber, both choices are c in all nine fills. If c is heavy but its heavy fiber is elsewhere, the two marks are in one outer fiber. For a prescribed ordered pair of distinct light axes, exactly one of the two heavy-fiber choices gives the right parity. This gives three fills; no repeated light direction is possible in a fiber. To see the parity convention without fixing a special pair, translate the heavy fiber to zero; this cyclically permutes the three positions within the common fiber and thus preserves the parity of the prescribed permutation. The remaining flip is precisely the relative outer fiber changing from 1 to 2.

If a different axis h is heavy, the marks lie in different fibers. Choosing the first mark's fiber as heavy contributes three if its direction is h and the other's is light; choosing the second mark's fiber is symmetric. Choosing the remaining fiber as heavy gives one for any ordered pair of light choices, because their assignments are independent. Sum over the four heavy axes to obtain the matrix. The auxiliary partition replay below independently verifies all 36 matrices, counting partitions as well as boundary assignments. [Shannon's retraction](https://github.com/eliottcassidy2000/math/commit/318547e18feb09205f1be1b4d51f98f6244d9934) gives the same answer in the full depth-123 board.

## 2. A projectively invariant probability law on the higher-rank minima

Let n=(3^d−1)/2, d≥2. Index the coordinates by PG(d−1,3) and take the ternary Hamming code given by a parity-check matrix consisting of representatives of these projective points. Every projective line has four points. Let K=n(n−1)/12 be the number of lines; this counts pairs of points twice, first globally and then inside their unique line.

Sample a minimum fill by choosing a projective line uniformly once, partitioning the code into fibers by freezing the coordinates outside that line, and independently choosing a uniform minimum nonagon fill in every fiber. This is a specified distribution **on** minimum fills; it is not claimed to be uniform over all minimum fills. The single-mark direction is uniform over all n coordinates. Indeed each coordinate belongs to (n−1)/3 lines and each of the four directions within a selected line has probability 1/4.

For distinct codewords x,y and a pair of proposed directions i,j, the baseline joint probability is

    i=j:   1/(4n)
    i!=j:  1/(16K).

There is no correction unless x−y has Hamming weight 3. In that case its support is contained in a **unique** projective line L (a linear dependence of three nonproportional parity-check columns). Let c be the fourth point of L. The correction is zero outside L×L; on L×L, add (A/108−J/16)/K, where A is the displayed count matrix with first coordinate c and J is the all-ones matrix. In particular the positive diagonal correction identifies c, and the three negative diagonal corrections identify the support. Every projective line can be recovered this way from some weight-three difference: any three points on that line give a dependence with all coefficients nonzero.

Proof: conditional on the selected projective line, directions fall in that line. If x,y differ outside it, the two nonagon fibers were sampled independently, yielding 1/16 on the selected coordinates. If they differ only inside, the fiber is the length-four [4,2,3] code, equivalent to the displayed nonagon by scaling and changing basis. Every nonzero difference in it has weight three: distinct codewords agree in exactly one of the four projection directions. Thus the only changed conditional joint law is at L. The diagonal baseline counts lines through i, while the off-diagonal one counts the unique line through i and j. This proves the claimed exact formula and the geometric decoder.

## Replay of the two-mark matrix

Every optimum nonagon fill uses one boundary triangle per codeword. Its 18 auxiliary positions are distinct, by distance three, and so are covered exactly once by the six remaining triangles. The code checks their exact covers before adding a filling to the two-mark count.

```js
console.log((()=>{

const C=[];for(let u=0;u<3;u++)for(let v=0;v<3;v++)C.push([u,v,(u+v)%3,(2*u+v)%3]);
let d=4,N=81,id=x=>x.reduce((z,i)=>3*z+i,0),bt=x=>1n<<BigInt(id(x));
const code=C.reduce((m,c)=>m|bt(c),0n),Q=[];
for(let j=0;j<4;j++)for(let g=0;g<N;g++){let p=g.toString(3).padStart(4,"0").split("").map(Number);if(p[j])continue;let L=0n;for(let s=0;s<3;s++){p[j]=s;L|=bt(p);}if(!(L&code))Q.push(L);}
const inc=Array.from({length:N},(_,i)=>Q.filter(q=>q&(1n<<BigInt(i))));
const B=C.map(p=>Array.from({length:4},(_,j)=>[0,1,2].filter(i=>i!==p[j]).reduce((m,i)=>m|bt(p.map((x,k)=>k===j?i:x)),0n)));
function partition(u){if(!u)return 1;let x=u&-u,i=x.toString(2).length-1,s=0;for(let q of inc[i])if((q&u)===q)s+=partition(u^q);return s;}
const F=[];
function f(t,A,m){if(t===9){let h=partition(m);if(h)F.push([A.slice(),h]);return;}
 for(let j=0;j<4;j++){A.push(j);f(t+1,A,m^B[t][j]);A.pop();}}
f(0,[],0n);
let base=null;
for(let i=0;i<9;i++)for(let j=i+1;j<9;j++){
 let c=C[i].findIndex((x,k)=>x===C[j][k]),A=Array.from({length:4},()=>Array(4).fill(0));
 for(let [w,h] of F)A[w[i]][w[j]]+=h;
 for(let a=0;a<4;a++)for(let b=0;b<4;b++)if(A[a][b]!== (a===b?(a===c?12:2):((a===c||b===c)?5:10)))throw Error("pair "+i+" "+j+" "+JSON.stringify(A));
 if(!base)base=[i,j,c,A];
}
return {fills:F.reduce((n,[,c])=>n+c,0),base};

})());
```
