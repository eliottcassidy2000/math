
function cv(a){let z=0;for(let i=0;i<a.length;){if(!a[i]){i++;continue;}let j=i+1;while(a[j])j++;z+=Math.ceil((j-i)/2);i=j;}return z;}
function F(p,T){let a=Array(T).fill(0).concat(p,Array(T).fill(0)),c=0;for(let i=0;i<T;i++){c+=cv(a);a=a.slice(1).map((x,j)=>x^a[j]);}return c}
function v2(A){let v=0;while(A){let par=0,t=A;while(t){par^=1;t&=t-1}if(par)return v;let B=0;for(let i=30;i>0;i--)if(A&(1<<i)){A^= (1<<i)|(1<<(i-1));B^=1<<(i-1);}if(A)throw Error("not divisible");A=B;v++;}throw Error("zero");}

const assert=require("node:assert/strict");let n=0;
for(let s=1;s<=6;s++){
 const T=2**s,H=2*3**(s-1),P=A=>{let x=Array(Math.max(...A)+1).fill(0);for(const a of A)x[a]=1;return x;};
 for(let m=1;m<=4;m++){const W=3**m,R=(W+1)/2,S=3**(m-1),G=(S-1)/2,N=T*2**m;
 for(const [A,w] of [[[0,1,T],H*W+(H-1)*R+S-G],[[0,1,T+1],H*W+H*R+1],[[0,T+1],(H-1)*W+(H+3)*R-G-2*S],[[0,T-1],(H-1)*W+H*R]]){assert.equal(F(P(A),N),w);n++;}}
}
console.log(n+" exact finite comparisons");
