while(<>){ chomp; my @f=split(/\t/,$_,-1);
  for(@f){ $_=join(";",sort split(/;/,$_,-1)) if index($_,";")>=0; }
  print join("\t",@f),"\n"; }
