# Four reads are the first point where immediate wedge gain misleads

In a uniform labelled tournament let W=4C₃−binom(n,3). The leading Hamilton-path fluctuation is 2W/[n(n−1)]. Here we optimize the explained variance of W itself, not the exact finite-order Hamilton-path count past three reads.

Given the read orientations, write d_i for the net revealed score of vertex i. The unqueried signs stay independent and fair. Reading i↔j changes the posterior mean of W by ±(d_i−d_j): expand the triangle observable into wedges, with a minus sign when both incident scores are read outward. Its conditional squared gain is (d_i−d_j)^2. Different steps are orthogonal martingale increments, so a Bellman recursion chooses an unread pair to maximize its squared gain plus the average of the two continuation values.

The exact explained variances for three through six reads, valid at n≥2 times the number of reads, are:

| Reads | Optimal | Best restricted to immediate-gain maximizers |
|---:|---:|---:|
| 3 | 5 | 5 |
| 4 | 10 | 37/4 |
| 5 | 127/8 | 31/2 |
| 6 | 375/16 | 367/16 |

This is an exhaustive finite recursion, not a randomized search. Apart from named vertices incident with a read edge, all vertices are interchangeable; there is at most one representative per admissible pair of named vertices, one per pair consisting of a named and fresh vertex, and one pair of fresh vertices. There are enough vertices to realize every such action at the stated n. The first arc is free to normalize by relabeling; its gain is zero. At four reads, begin with two spokes. If they disagree, do not close the triangle immediately even though this scores 4 in squared gain. Instead use one outer vertex to start a second pair, scoring 1 immediately but giving a last gain of 4 or 9. This gives branch value 7.5 instead of the greedy branch value 6. If spokes agree, a third spoke is optimal and gives branch value 10.5. Including the second read's 1 yields 10 overall. Thus the first two feedback scales already distinguish immediate signal from future opportunity.

```js
function solve(depth,greedy=false){let D=[1,-1], E=new Set(["0,1"]);function F(k){if(!k)return [0,[]];let n=D.length,A=[],max=0;for(let i=0;i<=n;i++)for(let j=i+1;j<=n+1;j++){if(j===n+1&&i!==n)continue;let key=i+','+j;if(E.has(key))continue;let q=((D[i]||0)-(D[j]||0))**2;max=Math.max(q,max);A.push([i,j,key,q]);}let best=-1,act=[];for(let [i,j,e,q] of A){if(greedy&&q<max)continue;E.add(e);while(D.length<=j)D.push(0);D[i]++;D[j]--;let a=F(k-1);D[i]-=2;D[j]+=2;let b=F(k-1);D[i]++;D[j]--;D.length=n;E.delete(e);let v=q+(a[0]+b[0])/2;if(v>best){best=v;act=[i,j,q,a,b]}}return [best,act]}return F(depth-1)}
for(let i=3;i<=6;i++) console.log(i,solve(i)[0],solve(i,true)[0]);
```
