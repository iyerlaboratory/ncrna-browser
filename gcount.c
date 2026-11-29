// gcount guides.txt genome.fna out.tsv : per guide, genome-wide exact 20-mer+NGG sites and seed(12 nt PAM-proximal)+NGG sites, both strands
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef uint64_t u64;
static int code(int c){switch(c){case 'A':case 'a':return 0;case 'C':case 'c':return 1;case 'G':case 'g':return 2;case 'T':case 't':return 3;}return -1;}
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); size_t cap=1<<20,n=0; u64*gk=malloc(cap*8); char line[256];
  while(fgets(line,256,f)){ u64 v=0; int ok=1; for(int i=0;i<20;i++){int c=code(line[i]); if(c<0){ok=0;break;} v=(v<<2)|c;} if(!ok)v=~0ULL; if(n==cap){cap*=2;gk=realloc(gk,cap*8);} gk[n++]=v; }
  fclose(f);
  size_t hs=1; while(hs<n*3) hs<<=1; u64*hk=malloc(hs*8); int64_t*hv=malloc(hs*8); memset(hk,0xff,hs*8);
  uint8_t*seedbm=calloc(1<<21,1);
  for(size_t i=0;i<n;i++){ u64 v=gk[i]; if(v==~0ULL)continue; u64 h=(v*0x9E3779B97F4A7C15ULL)>>20; h&=hs-1; while(hk[h]!=~0ULL&&hk[h]!=v)h=(h+1)&(hs-1); hk[h]=v; hv[h]=i; u64 s=v&0xFFFFFF; seedbm[s>>3]|=1<<(s&7);} 
  uint32_t*ex=calloc(n,4); uint32_t*seed=calloc(1<<24,4);
  FILE*g=fopen(argv[2],"r"); char buf[1<<16]; u64 fw=0,rv=0; int valid=0; int hdr=0;
  size_t r; 
  #define SITE(P) do{ u64 p=(P); u64 s=p&0xFFFFFF; seed[s]++; if(seedbm[s>>3]&(1<<(s&7))){ u64 h=(p*0x9E3779B97F4A7C15ULL)>>20; h&=hs-1; while(hk[h]!=~0ULL){ if(hk[h]==p){ex[hv[h]]++;break;} h=(h+1)&(hs-1);} } }while(0)
  while((r=fread(buf,1,sizeof buf,g))>0){
    for(size_t i=0;i<r;i++){ int ch=buf[i];
      if(hdr){ if(ch=='\n')hdr=0; continue; }
      if(ch=='>'){hdr=1;valid=0;fw=rv=0;continue;}
      if(ch=='\n'||ch=='\r')continue;
      int c=code(ch); if(c<0){valid=0;continue;}
      fw=((fw<<2)|c)&((1ULL<<46)-1); rv=(rv>>2)|((u64)(3-c)<<44); valid++;
      if(valid>=23){ if((fw&0xF)==10) SITE(fw>>6); if((rv&0xF)==10) SITE(rv>>6); }
    }
  }
  FILE*o=fopen(argv[3],"w");
  for(size_t i=0;i<n;i++){ uint32_t e=ex[i]; uint32_t s=(gk[i]==~0ULL)?0:seed[gk[i]&0xFFFFFF]; fprintf(o,"%u\t%u\n",e,s);} fclose(o);
  return 0; }
