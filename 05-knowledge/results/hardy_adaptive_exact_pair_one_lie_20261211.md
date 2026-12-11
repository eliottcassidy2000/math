# Adaptive exact pair queries: one lie costs n reads

The [fixed Clebsch pair-query bound](https://github.com/eliottcassidy2000/math/commit/d4cfd0e71bf732334c50adcc71f52e6d388184dd) generalizes to n candidates with cost ceil((6n−1)/5). Adaptivity changes the leading coefficient. With arbitrary repetitions allowed, the optimal adaptive budget for one bad answer is **n for every n≥6**. The small budgets for n=3,4,5 are 5,5,6; n=2 is impossible because its only pair is constant. This is an abstract extension of the six-slot physical model, not a new Clebsch surface.

## Lower bound: the last all-no read fails

Follow the transcript consisting entirely of “no.” To rule out a candidate on that transcript requires at least two queries containing it (two discrepancies), and each query has exactly two slots. Consequently fewer than n−1 queries cannot suffice. At n−1 queries, a successful all-no path would have exactly one candidate never queried and every other candidate queried twice. Immediately before its last question, there are therefore two once-queried candidates and one untouched candidate still compatible with the answers. One binary answer cannot separate three compatible candidates; each of them can give at least its truthful last reply. This excludes n−1 and proves the lower bound n.

At n=4 the standard transcript count needs 4(4+1)>2^4. At n=3 or 5, after the first answer keep the branch in which more candidates are truthful. With respectively 3 or 4 questions left, the needed leaf counts in that branch are 2(3+1)+1=9>8 and 3(4+1)+2=17>16. The count is a lower bound even under adaptive questioning: the distinct allowed transcripts under each surviving answer are obtained by choosing the one flipped index, or none, and different candidates must have disjoint sets of transcripts.

## Upper bound: repeat one pair twice and peel

For n≥8, ask the same pair twice.

- Two “no” answers eliminate the pair and leave one lie available on the other n−2 candidates. Apply induction.
- Two “yes” answers identify the pair but leave one lie available inside it. Repeat a query containing one of the pair and one excluded candidate three times, and take a majority.
- Mixed answers leave all candidates possible but exhaust the one lie. At most ceil(n/2) further truthful pair queries suffice: ask disjoint pairs and, after a positive answer, use an already excluded candidate as filler to split the identified pair. If the first pair is positive and none are excluded by earlier reads, any candidate outside the positive pair is now excluded. At the end, one can stop when only one or two candidates remain. Thus 2+ceil(n/2)≤n.

This proves the induction once bases n=6,7 are supplied. The following finite state replay certifies both bases and the small cases, using only actual pairs of distinct labels; it tests all possible lie positions on each policy.

~~~js
const pop=x=>x.toString(2).replace(/0/g,"").length;
for(const [n,k] of [[3,5],[4,5],[5,6],[6,6],[7,7]]){
 const full=(1<<n)-1;const P=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)P.push((1<<i)|(1<<j));
 const mem=new Map(),key=(a,b,q)=>[a,b,q].join(",");
 const step=(a,b,t,y)=>{const v=y?t:full^t;return [a&v,(b&v)|(a&(full^v))];};
 function solve(a,b,q){
  if(pop(a|b)<=1)return true;
  if(!q||pop(a)*(q+1)+pop(b)>2**q)return false;
  const s=key(a,b,q);if(mem.has(s))return !!mem.get(s);
  for(const t of P)if([0,1].every(y=>solve(...step(a,b,t,y),q-1))){
    mem.set(s,t);return true;
  }
  mem.set(s,0);return false;
 }
 if(solve(full,0,k-1)||!solve(full,0,k))throw Error([n,k]);
 for(let i=0;i<n;i++)for(let lie=-1;lie<k;lie++){
  let a=full,b=0,q=k;
  while(pop(a|b)>1){
   const t=mem.get(key(a,b,q));if(!t)throw Error("missing policy");
   [a,b]=step(a,b,t,!!(t&(1<<i))!==(k-q===lie));
   q--;
  }
  if((a|b)!==(1<<i))throw Error([n,i,lie]);
 }
}
~~~

The asymptotic 20% fixed-bank overhead is therefore a genuine adaptivity effect: every fixed query contributes two incidences, but only the adaptive policy may reuse that incidence twice and then decide whether it has spent the lie. This is not the same problem as decoding a whole Rule 30 row, where the hidden state is an arbitrary vector and the physical probe set is different.
