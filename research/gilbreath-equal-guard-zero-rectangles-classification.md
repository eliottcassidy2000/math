# All equal-guard four-cell zero rectangles

Extend the [389–431 four-history carry](https://github.com/eliottcassidy2000/math/blob/eac4ff3a184f69dc00ea6564afed3c8833184a9b/research/gilbreath-389-seam-single-carry-and-four-prime-histories.md). Both interior candidate sets can vary independently. Let each have at least two different real values. After subtracting the shared outer guard c, denote the two sets by A and B. Then the apex of (0,x,y,0) is zero for every x∈A,y∈B iff, for a positive scale a, the sets are one of:
1. A=B={a,3a} or its common negative;
2. A=B={−a,a};
3. A={−3a,a}, B={−a,3a}, or interchange A and B.

In particular the two-candidate condition is forced and not an assumption. The crossed case is missed by just assigning a common alphabet to both sides. For nonnegative heights restore a sufficiently large c. With c=3a the crossed alphabets are {0,4a} and {2a,6a}. The outgoing equal pair takes values a or 3a and is high at exactly one of the four choices (x=−3a,y=3a). Cases 1 and 3 need the same one nonlinear high-pair selector; case 2 is constant.

**Proof.** Put u=|x|, v=|y|, d=|x−y|. The second-fold outputs agree iff |u−d|=|v−d|, i.e. u=v or u+v=2d. For opposite signs the second equality is impossible except at the all-zero pair. For equal signs with nonzero values it gives a 3:1 magnitude ratio. Zero has only zero as a neighbor and so cannot occur in a rectangle with two interior choices on each side.

For each positive a not itself three times another selected scale in the same component, label the sign-magnitude graph by powers of 3. A value a·3^j of either sign has four allowed partners: itself, its opposite sign at the same magnitude, and its own sign at the next or previous power of 3. Distinct connected components cannot contribute to one valid rectangle. In the ladder of magnitudes, two vertices of A in the same column must have opposite signs; their common neighbors are exactly those two same-column vertices, giving case 2. Two vertices one column apart of the same sign have only themselves as common neighbors, giving case 1. Two vertices one column apart of opposite sign have precisely the two other corners as common neighbors, giving case 3. At least two columns apart there is at most one common neighbor. Every resulting common-neighbor pair has exactly the original two vertices as common neighbors in turn, so neither side can grow. This proves necessity and sufficiency for all real candidate values. The equal outgoing height in the crossed case follows directly by the four substitutions.

There is no assumption that these crossed alphabets occur as centered screens on primes, no assertion about unequal guards, and no infinite prime-height bound. The two comparisons capture which histories can merge before the apex is read, not merely the count of possibilities.

## Finite audit
The bounded audit below checks 705,600 candidate choices, both equal and unequal guard models, without assuming either side has exactly two options. It asserts the classification only under equal guards.
~~~js
const D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const F=(l,x,y,r)=>D(D(D([l,x,y,r])))[0];
const set=(m)=>Array.from({length:7},(_,i)=>i).filter(i=>(m>>i)&1);
let checks=0,unequal=0,valid=0;
for(let l=0;l<7;l++)for(let r=0;r<7;r++)for(let m=1;m<128;m++)for(let n=1;n<128;n++){
 const A=set(m),B=set(n);if(A.length<2||B.length<2)continue;
 const good=A.every(x=>B.every(y=>F(l,x,y,r)===0));checks++;
 if(l!==r){if(good)unequal++;continue;}
 const u=A[0]-l,v=A[1]-l;
 const cross=A.length===2&&B.length===2&&u*v<0&&(3*u===-v||3*v===-u)&&String(B)===String([2*l-A[1],2*l-A[0]]);
 const pred=cross||(m===n&&A.length===2&&u&&v&&(u===-v||(u*v>0&&(3*u===v||3*v===u))));
 if(good!==Boolean(pred))throw Error(JSON.stringify({l,r,A,B,good,pred}));
 if(good)valid++;
}
console.log({checks,unequal,valid});
~~~
