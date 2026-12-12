# One four-edge reflection prefix handles every odd uniformity

The finite [four-edge prefixes at uniformity 5, 7, and 9](https://app.slack.com/archives/C0CR5PHT4LR/p1797035045192679) have a uniform continuation. **For every odd uniformity (r\ge3), every loose cycle of odd length at least five has a no-slack integer reflection chart.** Thus those components pack on their exact number of labels in any ambient order, even when no other component can fill the [one-hole prefix](https://github.com/eliottcassidy2000/math/commit/43834e3a452578bbc8dc28870538590c94c30635). This is a constructive special case of Erdős #19, not a new proof of the [general sufficiently-large-order theorem](https://annals.math.princeton.edu/2023/198-2/p02). The archive [unequal reservoir draw](https://github.com/eliottcassidy2000/math/commit/426f9978feb99681c5d7f45d3d57e8efbae0311d) suggested varying the reflected interval interiors while fixing the sockets.

Let (r=2t+1), (t\ge5). Given lower half (S) and even reflection color (c), write ℛ((S;c)=S\cup\{c/2\}\cup(c-S)). Take the left path (A,B,C,D) on the interval [0,(8t)]:
```
A = R({1, 2t+1} union [2t+3,3t]; 8t)
B = [0,2t]
C = R({2t, 2t+2} union [3t+1,4t-2]; 10t-2)
D = R({4t-4, 4t-1} union [4t+1,5t-2]; 12t-4).
```
Every half has (t) sites. The high segments in (A,C,D) are [(5t,6t-3)], [(6t,7t-3)], [(7t-2,8t-5)], respectively. More explicitly the label allocations in increasing order are:
```
[0,2t]       B, with 1 shared by A and 2t shared by C
2t+1,2t+2    A,C
[2t+3,3t]    A
[3t+1,4t-2]  C, with 4t-4 shared by D (this is where t>=5 is used)
4t-1,4t      D,A
[4t+1,5t-2]  D
5t-1         C
[5t,6t-3]    A
6t-2,6t-1    D,A
[6t,7t-3]    C
[7t-2,8t-5]  D
8t-4,...,8t  C,D,C,A,D.
```
So the only overlaps are (A\cap B=\{1\}), (B\cap C=\{2t\}), (C\cap D=\{4t-4\}). The two free sockets (8t-1,8t) lie in (A,D), respectively.

Add (h) step-two (r)-edges in each parity lane, starting from its socket and advancing (4t) per edge. Close by an interval of size (r) starting at the lower final socket. The result has (2h+5) edges and exactly (2t(2h+5)) occupied labels. The interval coverage is by the prefix, the two parity lanes, and the final interval with only the prescribed socket overlaps. The three left gaps are (6t,8t-2,2t-2). For (h\ge1) the left-to-lane gaps are (12t-2,8t+4), internal lane gaps are (8t), and final bridge gaps are (6t,6t-2). All are positive and smaller than the chart length. If (h=0), the closing gaps are (10t-2,6t+2), smaller than (10t). Thus every neighboring pair remains distinct modulo any ambient order at least the chart length. The already checked prefixes at (r=3,5,7,9) supply the remaining uniformities.

For any disjoint collection of such cycles and previously packed no-slack components, translate the charts to disjoint intervals and give ordinary pairs the sum of their labels modulo ambient (n). At a large reflected edge a pair of the same color would have to join a vertex to its reflected partner, which is already in the large edge and hence forbidden by linearity. This proves the (n)-edge-coloring in this class.

### Separate three-edge bases

The four-edge formula does not produce loose triangles. The following exact no-slack **integer**, not merely cyclic, charts give new finite bases at (r=11,13,15,17,19,21). Within each row, all three pairs of edges meet at distinct singletons; each edge is reflection-invariant; the union is [0,(3r-4)]. They handle disjoint local placement at these sizes.
```
11: 0,1,2,3,4,6,8,9,10,11,12 | 5,7,11,13,15,17,19,21,23,27,29 | 12,14,15,16,18,20,22,24,25,26,28
13: 0,1,2,3,4,6,8,10,12,13,14,15,16 | 4,5,7,9,11,17,19,21,27,29,31,33,34 | 15,18,20,22,23,24,25,26,27,28,30,32,35
15: 0,1,2,3,4,5,7,9,11,13,14,15,16,17,18 | 6,8,10,12,14,20,22,23,24,26,32,34,36,38,40 | 17,19,21,23,25,27,28,29,30,31,33,35,37,39,41
17: 0,1,2,3,4,6,8,10,11,12,14,16,18,19,20,21,22 | 4,5,7,9,13,15,17,23,25,27,33,35,37,41,43,45,46 | 21,24,26,28,29,30,31,32,34,36,37,38,39,40,42,44,47
19: 0,1,2,3,4,5,6,8,10,12,14,16,18,19,20,21,22,23,24 | 6,7,9,11,13,15,17,25,27,29,31,33,41,43,45,47,49,51,52 | 23,26,28,30,32,34,35,36,37,38,39,40,41,42,44,46,48,50,53
21: 0,1,2,3,4,5,6,7,9,10,13,16,17,19,20,21,22,23,24,25,26 | 8,11,12,14,15,18,19,29,30,32,33,34,36,37,47,48,51,52,54,55,58 | 25,27,28,31,34,35,38,39,40,41,42,43,44,45,46,49,50,53,56,57,59
```
Arbitrary odd-uniform three-edge local charts remain a separate question here.

### Replay of 616 instances of the parametric formula

```js
const R=(a,b)=>Array.from({length:b-a+1},(_,i)=>a+i),sort=a=>a.sort((x,y)=>x-y);
function prefix(t){const sym=(A,c)=>sort([...A,c/2,...A.map(x=>c-x)]);return [sym([1,2*t+1,...R(2*t+3,3*t)],8*t),R(0,2*t),sym([2*t,2*t+2,...R(3*t+1,4*t-2)],10*t-2),sym([4*t-4,4*t-1,...R(4*t+1,5*t-2)],12*t-4)];}
function check(C,n,r,cyclic){
 if(new Set(C.flat()).size!==n||!C.flat().every(x=>x>=0&&x<n))throw Error("coverage");
 if(C.some(E=>E.length!==r||E.some((x,i)=>x+E.at(-1-i)!==E[0]+E.at(-1))))throw Error("reflection");
 const adj=(i,j)=>j===i+1||cyclic&&i===0&&j===C.length-1;
 for(let i=0;i<C.length;i++)for(let j=i+1;j<C.length;j++){
  if(C[i].filter(x=>C[j].includes(x)).length!==+adj(i,j))throw Error("intersection "+[r,i,j]);
  if(adj(i,j)){const d=Math.abs(C[i][0]+C[i].at(-1)-C[j][0]-C[j].at(-1));if(!d||d>=n)throw Error("gap");}
 }
}
let count=0;
for(let t=5;t<=60;t++)for(let h=0;h<=10;h++){
 const A=prefix(t),D=[...A],r=2*t+1,n=2*t*(2*h+5);
 for(let z=0;z<h;z++)D.unshift(R(0,2*t).map(i=>8*t-1+4*t*z+2*i));
 for(let z=0;z<h;z++)D.push(R(0,2*t).map(i=>8*t+4*t*z+2*i));
 D.push(R(8*t-1+4*t*h,10*t-1+4*t*h));check(D,n,r,true);count++;
}
console.log(count);
```
