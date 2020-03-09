import sys
import datetime

FMT='%a %b %d %H:%M:%S %Z %Y'
PATTERN="Begin PBS"
RSC_PATTERN="Resources"
#Resources:  walltime=08:00:00,nodes=32:ppn=16,neednodes=32:ppn=16

print("LOG", "NODES", "PPN", "NPROC", "RUNTIME")
for fname in sys.argv[1:]:
   start_time = None
   end_time = None
   nodes_ppn = ""
   nodes = ""
   ppnode = ""
   nproc = ""
   with open(fname) as fx:
      for line in fx:
          if line.strip().startswith(PATTERN):
              if start_time is None:
                  elts = line.split()
                  start_time = datetime.datetime.strptime(" ".join(elts[3:]), FMT)
              else:
                  elts = line.split()
                  end_time = datetime.datetime.strptime(" ".join(elts[3:]), FMT)
                  break
   with open(fname) as fx:
      for line in fx:
          if line.strip().startswith(RSC_PATTERN):
                  elts = line.split(",")
                  nodes_ppn = elts[1] 
                  nodes = elts[1].split(":")[0].replace("nodes=", "")
                  ppnode = elts[1].split(":")[1].replace("ppn=", "")
                  nproc = str(int(nodes) * int(ppnode))
                  break
   dtime = end_time - start_time
   dsecs = (dtime.days * 24 * 3600) + (dtime.seconds)
   print(fname, nodes, ppnode, nproc, end_time-start_time, dsecs)
