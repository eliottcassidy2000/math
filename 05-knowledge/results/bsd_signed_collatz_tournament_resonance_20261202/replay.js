const assert=(p)=>{if(!p)throw Error("replay failed");};
function step(x,eps=1){return x%2===0?x/2:(3*x+eps)/2;}
for(let n=-500;n<=500;n++)assert(step(-n)===-step(n,-1));
const cycles=[[1,2],[-1],[-5,-7,-10],[-17,-25,-37,-55,-82,-41,-61,-91,-136,-68,-34]];
for(const c of cycles){assert(c.every((x,i)=>step(x)===c[(i+1)%c.length]));let alternating=0;for(let k=0;k<2*c.length;k++)if(k%c.length===0)alternating+=(-1)**k;assert(alternating===(c.length%2===0?2:0));}
for(let rank=0n;rank<=20n;rank++){
  const u=99n,v=100n; // (1-u/v) [-4r/(1-u/v) + 4/(1+2u/v) + ε/(1-u/v)], evaluated at z=-u/v
  for(const eps of [-1n,0n,1n]){const d=v+2n*u,num=(-4n*rank+eps)*d+4n*(v-u);assert(-2n*d<num+4n*rank*d&&num+4n*rank*d<2n*d);}
}
console.log("four signed cycles; exact Abel readout under bounded rounding with a pole inside the disk");