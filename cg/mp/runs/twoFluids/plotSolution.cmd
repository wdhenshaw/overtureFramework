# 
# Plot results 
#
#  plotStuff plotSolution -show=twoFluidsG16 -sol=11 21 31 
#
# 
$show="fourHeatedDisks.show"; $name=""; $res=1024; 
$Tmin1=0; $Tmax1=-1; 
$Tmin2=0; $Tmax2=-1; 
$field="T"; $res=1024;
$domain1="lowerDomain"; $domain2="upperDomain"; 
$numStreamLines1=80; $arrowSize1=0.03; 
$numStreamLines2=50; $arrowSize2=0.015; 
@sol= ();  # list of solutions to plot, this must be null for GetOptions to work, defaults are given below
# ----------------------------- get command line arguments --------------------------------------- 
GetOptions( "show=s"=>\$show, "name=s"=>\$name,"solution=i"=>\$solution,"Tmin1=f"=>\$Tmin1,"Tmax1=f"=>\$Tmax1 ,\
            "numToPlot=i"=>\$numToPlot,"domain1=s"=>\$domain1,"domain2=s"=>\$domain2,"sol=i{1,}"=>\@sol, "field=s"=>\$field,\
            "Tmin2=f"=>\$Tmin2,"Tmax2=f"=>\$Tmax2,"res=i"=>\$res  ); 
# 
if( $name eq "" ){ $name=$show; }
#
$show 
# 
# -- set displacement components for Godunov 
frame series:$domain1
# derived types 
# speed 
# exit 
# 
# previous 
# plot:stressNorm 
DISPLAY AXES:0 0
solution:$sol[0]
#
plot:T
contour 
  plot contour lines (toggle)
  vertical scale factor 0.0
  if( $Tmax1>$Tmin1 ){ $cmd="min max $Tmin1 $Tmax1"; }else{ $cmd="#"; }
  $cmd
exit
#
frame series:$domain2
plot:T
contour 
  plot contour lines (toggle)
  vertical scale factor 0.0
  if( $Tmax2>$Tmin2 ){ $cmd="min max $Tmin2 $Tmax2"; }else{ $cmd="#"; }
  $cmd
exit
# plot streamlines if chosen
if( $field eq "streamLines" ){ $cmd="erase"; }else{$cmd="#"; }
$cmd
if( $field eq "streamLines" ){ $cmd="frame series:$domain1\n stream lines\n  streamline density $numStreamLines1\n arrow size $arrowSize1\n exit"; }else{ $cmd="#"; }
$cmd
# plot streamlines if chosen
if( $field eq "streamLines" ){ $cmd="frame series:$domain2\n stream lines\n  streamline density $numStreamLines2\n arrow size $arrowSize2\n exit"; }else{ $cmd="#"; }
$cmd
# for vertical channel, zoom a bit
## set view:0 0.0274943 0.233573 0 1.87379 1 0 0 0 1 0 0 0 1
#
pause
if( $res ne 1024 ){ $cmd="hardcopy vertical resolution:0 $res\n hardcopy horizontal resolution:0 $res\n line width scale factor:0 3"; }else{ $cmd="#"; }
$cmd 
#
$cmd="#"; 
for( $i=0; $i<=$#sol; $i++ ){ $cmd .= "\n solution:$sol[$i]\n \$plotName = $name . \"$field$sol[$i].ps\"; \n hardcopy file name:0 \$plotName\n hardcopy save:0"; }
$cmd

