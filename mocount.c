// mocount tiles.txt rna.fna counts.txt : occurrences of each 25-mer (sense) in a transcript FASTA
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef uint64_t u64;
static int code(int c){switch(c){case 'A':case 'a':return 0;case 'C':case 'c':return 1;case 'G':case 'g':return 2;case 'T':case 't':case 'U':case 'u':return 3;}return -1;}
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); size_t cap=1<<20,n=0; u64*q=malloc(cap*8); char line[256];
  while(fgets(line,256,f)){ u64 v=0; for(int i=0;i<25;i++) v=(v<<2)|code(line[i]); if(n==cap){cap*=2;q=realloc(q,cap*8);} q[n++]=v; }
  fclose(f);
  size_t hs=1; while(hs<n*3) hs<<=1; u64*hk=malloc(hs*8); int64_t*hv=malloc(hs*8); memset(hk,0xff,hs*8);
  for(size_t i=0;i<n;i++){ u64 h=(q[i]*0x9E3779B97F4A7C15ULL)>>20; h&=hs-1; while(hk[h]!=~0ULL&&hk[h]!=q[i])h=(h+1)&(hs-1); hk[h]=q[i]; hv[h]=i; }
  uint32_t*ct=calloc(n,4);
  FILE*g=fopen(argv[2],"r"); static char buf[1<<16]; u64 w=0; int valid=0,hdr=0; size_t r; const u64 M=(1ULL<<50)-1;
  while((r=fread(buf,1,sizeof buf,g))>0) for(size_t i=0;i<r;i++){ int ch=buf[i];
    if(hdr){ if(ch=='\n')hdr=0; continue; }
    if(ch=='>'){hdr=1;valid=0;w=0;continue;}
    if(ch=='\n'||ch=='\r')continue;
    int c=code(ch); if(c<0){valid=0;continue;}
    w=((w<<2)|c)&M; if(++valid>=25){ u64 h=(w*0x9E3779B97F4A7C15ULL)>>20; h&=hs-1; while(hk[h]!=~0ULL){ if(hk[h]==w){ct[hv[h]]++;break;} h=(h+1)&(hs-1);} } }
  FILE*o=fopen(argv[3],"w"); for(size_t i=0;i<n;i++) fprintf(o,"%u\n",ct[i]); fclose(o); return 0; }
