import sys
E=[int(l,16) for l in open(sys.argv[1])]
rep=int(sys.argv[2],16); a=int(sys.argv[3])
L=sorted((rep^e)&~(1<<a) for e in E if bin(rep^e).count('1')==16 and (rep^e)>>a&1)
open(sys.argv[4],'w').write(''.join('%08X\n'%x for x in L)); print(len(L))
