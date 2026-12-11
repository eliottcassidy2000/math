# Exact arithmetic for the missing-contact clearance detour

[Euler's clearance reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1796993952860609) gives steps \(-r\) and \(r+1\) on \(\mathbb Z/n\), with the direct plus arc from \(-1\) to \(r\) removed. Translate the start to zero and write \(M=r+1\); the target is \(M\). Let \(a,b\) count plus and minus moves in a detour. Except for the degenerate zero or coincident-step cases, the exact realizability test is:
\[
 Ma-rb\equiv M\pmod n,\quad a\ge0,\quad b\ge2,\quad
 \begin{cases}
 a\le(b-1)c,&\gcd(M,n)=1,\quad c=rM^{-1}\bmod n\in\{1,\ldots,n-1\},\\
 \text{no further constraint},&\gcd(M,n)>1 .
 \end{cases}
\]
This is a test for an actual walk, not just its endpoint. Minimize \(a+b\) over the legal counts to obtain the exact linear-clearance surcharge. If \(M=n\) the distance is zero; if \(2r+1\equiv0\bmod n\) and \(M<n\) the retained minus arc is a one-step route.

**The forbidden contact becomes a staircase.** Any nontrivial detour starts and ends in a minus move: the only plus arc into its target is the removed one. After its first minus, at a stage with \(i\) plus moves and \(j\) minus moves completed, the next plus is forbidden precisely when \(Mi-rj\equiv0\bmod n\). If \(\gcd(M,n)>1\), this never happens with \(j=1\); do the plus run there, then all remaining minuses. If \(\gcd(M,n)=1\), the obstacle is \(i\equiv cj\bmod n\). For each fixed number of plus moves, the reachable minus counts before the reserved final minus form an upper interval: one can insert more minus moves at any moment. Thus greedily spending one extra minus only when the next plus is blocked gives the smallest required minus count at every plus index. Its first obstruction with \(j=1\) is \(i=c\); after spending a minus there, the first obstruction with \(j=2\) occurs at \(2c\), because \(0<c<n\). Inductively the obstructions occur at \(c,2c,3c,\ldots\). With \(b-1\) minuses available before the final one, the number of plus steps can be at most \((b-1)c\), and every count up to this value is realized. This establishes both directions and constructs a physical optimum.

**One arithmetic loop, no graph search.** Put \(g=\gcd(2r+1,n)\), \(N=n/g\), and \(v=M((2r+1)/g)^{-1}\bmod N\). A candidate length \(L=a+b\) must satisfy \(L\equiv1\bmod g\) because \(\gcd(M,2r+1)=1\), and then \(b\equiv v(L-1)/g\bmod N\). For each such \(L\), the least permissible \(b\) is
\[
 B_L+\left(v(L-1)/g-B_L\bmod N\right),\quad
 B_L=\begin{cases}\max(2,\lceil(L+c)/(c+1)\rceil),&\gcd(M,n)=1,\\2,&\text{otherwise}.\end{cases}
\]
The first \(L\) for which this is at most \(L\) is the answer. Euler's nonwrapping detour bounds the search by \(2r+2\). When \(s=n-r\ge3\), the alternative integer lift with steps \(+s\) and \(-(s-1)\) supplies the bound \(2s\): take \(b=s-1,\ a=s+1\). These counts satisfy the staircase since \(b\ge2\) and, when \(c\) is defined, \((s-1)c\equiv s\bmod n\); the only possible cases \(c=1,2\) can also be avoided by using the route \(b\) positive \(+s\) moves first until the staircase, or by the direct endpoint construction below. No universal \(2s\) bound is needed in the arithmetic loop.

**Linear surcharge even at a nearly full stretch.** On the edge \(r=n-2\) the steps are \(-1\) and \(+2\), and \(c=2\). The constraints force \(a=2b+1-jn\) with \(j\ge1\), since \(a\le2b-2\). Taking \(j=1,b=\lfloor n/2\rfloor\) gives the exact optimum for \(n\ge5\): it is \((n-1)/2\) at odd \(n\), \(n/2+1\) at even \(n\). Choices \(j\ge2\) already require \(b\ge n\). At \(n=14,r=12\), endpoint-only arithmetic incorrectly suggests length seven; the exact surcharge is eight. In particular the missing edge costs a linear, not merely unbounded, amount on this explicit family.

Independent breadth-first search confirms the arithmetic decoder in all 28,679 cases with \(3\le n\le240,\ 1\le r<n\).

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function mod(a,n){return (a%n+n)%n}
function inv(a,n){let a0=n,x=1,y=0;while(a){let t=Math.floor(a0/a);[a0,a]=[a,a0%a];[x,y]=[y-t*x,x]}return mod(y,n)}
function dist(n,r){let M=r+1;if(M===n)return 0;if((2*r+1)%n===0)return 1;let g=gcd(2*r+1,n),N=n/g,v=M*inv((2*r+1)/g,N);for(let L=1+g;L<=2*r+2;L+=g){const b=2+mod(v*((L-1)/g)-2,N);if(b<=L)return L}throw Error("none")}
function bfs(n,r){let M=r+1,A=Array(n).fill(-1),v=[0];A[0]=0;while(v.length){let x=v.shift();if(x===M%n)return A[x];let ne=[mod(x-r,n)];if(x)ne.push((x+M)%n);for(let y of ne)if(A[y]<0){A[y]=A[x]+1;v.push(y)}}return Infinity}
function arith(n,r){let M=r+1;if(M===n)return 0;if((2*r+1)%n===0)return 1;let g=gcd(2*r+1,n),N=n/g,v=M*inv((2*r+1)/g,N),c=gcd(M,n)===1?mod(r*inv(M,n),n):0;for(let L=1+g;L<=2*r+2;L+=g){const z=Math.max(2,c?Math.ceil((L+c)/(c+1)):2),b=z+mod(v*((L-1)/g)-z,N);if(b<=L)return L}throw Error("none "+n+" "+r)}
let checks=0;
for(let n=3;n<=240;n++)for(let r=1;r<n;r++){
 if(arith(n,r)!==bfs(n,r))throw Error("distance");
 checks++;
}
console.log(checks);
~~~

## The largest surcharge at fixed total width

The exact worst surcharge over \(r+s=n\), for \(n\ge4\), is
\[
 \max_{1\le r<n}\operatorname{dist}(-1,r)=
 \begin{cases}
 n/2+1, & n\ \text{even},\\
 (n+1)/2, & n\ \text{odd and }3\nmid n,\text{ or }n=9,\\
 (n-1)/2, & 3\mid n,\ n\ \text{odd},\ n\ge15 .
 \end{cases}
\]
Thus Euler's unbounded surcharge is actually at most about half the total width, and this cannot be improved uniformly.

If \(d=\gcd(M,n)>1\), \(M<n\), take \(b=d\); the congruence has an \(a\in[0,n/d-1]\), and there is no staircase restriction. This costs at most \(d+n/d-1\le n/2+1\). If \(n\) is odd with \(n\ge15\), both nontrivial factors are at least 3; their product condition gives \(d+n/d-1\le(n-1)/2\) since \((d-2)(n/d-2)\ge3\).

Otherwise multiply residues by \(M^{-1}\); the retained steps are \(+1\) and \(-c\), the deleted arc is \(0\to1\), and \(c=1-M^{-1}\bmod n\). Apart from the coincident-step case, \(2\le c\le n-2\). The staircase congruence is exactly \(bc-a=jn-1\) with \(j\ge1\); the latter automatically implies the staircase bound. For \(c\le\lfloor n/2\rfloor\), choose \(b=\lceil(n-1)/c\rceil,\ a=bc-n+1\), giving \(L\le(n-1)/c+c\). For \(c>\lfloor n/2\rfloor\), set \(s'=n-c\), choose \(b=\lfloor(n+1)/s'\rfloor,\ a=n+1-bs'\); this gives \(j=b-1\ge1\) and \(L\le(n+1)/s'+s'-1\).

For even \(n=2h\), the first bound on \(2\le c\le h-1\) and second on \(2\le s'\le h\) are both strictly below \(h+2\) by convexity and their endpoint values (the center \(c=h\) has \(L=3\)). For odd \(n=2h+1\ge15\), the first bound is strictly below \(h+1\) on \(3\le c\le h-2\); the remaining \(c=2,h-1,h\) cost respectively \(h,h,2\). The second bound is strictly below \(h+1\) on \(3\le s'\le h-1\), and \(s'=h\) gives 4. The one remaining case \(s'=2\) costs \(h+1\) and can occur only when \(3\nmid n\), because \(M^{-1}\equiv3\bmod n\). Applying the displayed exact distance test to \(4\le n\le13\) gives maxima \(3,3,4,4,5,5,6,6,7,7\).

For attainments, the family \(r=n-2\) above gives \(n/2+1\) at even \(n\) and \((n-1)/2\) at odd \(n\). At odd \(n\) coprime to three, take \(M=3^{-1}\bmod n\). In the normalized coordinates both moves are positive, 1 or 2, and the first move cannot be 1. The first reachable representative of the target is therefore \(n+1\), attained by \((n+1)/2\) moves of size 2. The exceptional \(n=9\) attains 5 at \(r=5\).
