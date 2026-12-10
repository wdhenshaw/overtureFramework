#**************************************************************************
#
#  Overset grid for two fluid domains to illustrate FSI and CHT
#     LOWER DOMAIN 
#     UPPER DOMAIN 
#
# *  Usage:
#    ogen noplot twoFuildsGrid -factor=[1|2...] -interp=[e,i] -order=[2,4,6,8] -nCylx=[1|2|...] -outerBC=[d|xPeriodic]
# 
# Examples:
#   ogen -noplot twoFluidsGrid -factor=2 -order=2 -interp=e
#   ogen -noplot twoFluidsGrid -factor=4 -order=2 -interp=e
# 
# 
#**************************************************************************
$prefix = "twoFluidsGrid"; 
$order=2; $factor=1; $interp="i"; $name=""; # default values
$orderOfAccuracy = "second order"; $ng=2; $interpType = "implicit for all grids";
$outerBC="dirichlet"; # sets BC on outer boundary
$ml=0;
$xa=-1.;   $xb=1.0;  
$yal=-.5;  $ybl=0.0;  # lower 
$yau=0.0;  $ybu=0.5;  # upper 
$nCylx=0;  # number of cylinders in the lower domain
$numGhost=-1;  # if this value is set, then use this number of ghost points
GetOptions( "order=i"=>\$order,"factor=f"=>\$factor,"xa=f"=> \$xa,"xb=f"=> \$xb,\
            "angle=f"=> \$pipeAngle,"startAngle=f"=> \$pipeAngleStart,"interp=s"=> \$interp,\
            "option=s"=> \$option,"rgd=s"=> \$rgd,"name=s"=> \$name,"deltaRadius0=f"=> \$deltaRadius0,\
            "numGhost=i"=>\$numGhost,"outerBC=s"=> \$outerBC,"prefix=s"=> \$prefix,"ml=i"=>\$ml,\
            "yal=f"=> \$yal,"ybl=f"=> \$ybl,"yau=f"=> \$yau,"ybu=f"=> \$ybu,"nCylx=f"=> \$nCylx );
#
if(    $order eq 4 ){ $orderOfAccuracy="fourth order"; $ng=2; }\
elsif( $order eq 6 ){ $orderOfAccuracy="sixth order";  $ng=4; }\
elsif( $order eq 8 ){ $orderOfAccuracy="eighth order"; $ng=6; }
if( $interp eq "e" ){ $interpType = "explicit for all grids"; }
# 
$suffix = ".order$order"; 
if( $numGhost ne -1 ){ $ng = $numGhost; } # overide number of ghost
if( $numGhost ne -1 ){ $suffix .= ".ng$numGhost"; } 
if( $ml ne 0 ){ $suffix .= ".ml$ml"; }
if( $outerBC eq "xPeriodic" ){ $prefix = $prefix . "Xp"; }
if( $nCylx>0 ){ $prefix=$prefix . "$nCylx" . "Cyls"; }
if( $name eq "" ){$name = "$prefix" . "$interp$factor" . $suffix . ".hdf";}
# 
$pi=4.*atan2(1.,1.);
# -- convert a number so that it is a power of 2 plus 1 --
#    ml = number of multigrid levels 
$ml2 = 2**$ml; 
# printf("ml=$ml\n");
# pause
sub intmg{ local($n)=@_; $n = int(int($n+$ml2-2)/$ml2)*$ml2+1; return $n; }
sub max{ local($n,$m)=@_; if( $n>$m ){ return $n; }else{ return $m; } }
#
#
# domain parameters:  
$ds = .1/$factor; # target grid spacing
#
#
$bcInterface=100;  # bc for interfaces
$ishare=100;
# 
create mappings 
#
  rectangle 
    mappingName
      lowerGrid
    set corners
     $xa $xb $yal $ybl 
    lines
      $nx=intmg( ($xb-$xa)/$ds+1.5 );
      $ny=intmg( ($ybl-$yal)/$ds+1.5 );
      $nx $ny
    boundary conditions
      $cmd="1 2 3 $bcInterface 5 6";
      if( $outerBC eq "xPeriodic" ){ $cmd="-1 -1 3 $bcInterface"; }
      $cmd
    exit 
#
  rectangle 
    mappingName
      upperGrid
    set corners
     $xa $xb $yau $ybu 
    lines
      $nx=intmg( ($xb-$xa)/$ds+1.5 );
      $ny=intmg( ($ybu-$yau)/$ds+1.5 );
      $nx $ny
    boundary conditions
      $cmd="1 2 $bcInterface 4 5 6";
      if( $outerBC eq "xPeriodic" ){ $cmd="-1 -1 $bcInterface 4"; }
      $cmd
    exit 
#  
# Make the master "cylinder"
#  
  $innerRadius=0.05; 
  $nr = intmg(5 + $ng);
  $deltaRadius=($nr-3)*$ds;
  $xc1=0.; $yc1=0;
  annulus 
    mappingName 
      Annulus
    $outerRadius=$innerRadius+$deltaRadius;
    inner and outer radii 
      $innerRadius $outerRadius
    #
     center: $xc1, $yc1
     $nTheta= intmg((2.*$pi*$outerRadius)/$ds+1.5 );
    lines 
      $nx=$nTheta; 
      $ny=intmg( ($deltaRadius)/$ds+2.5 );
      $nx $ny
    boundary conditions 
      -1 -1 5 0 
    share
      # material interfaces are marked by share>=100
      0 0 0 0 
    exit 
#
# --- Now make a collection of cylinders ------------
#
$count=0; $mappingsList="#"; 
sub makeDisk\
{ local($xc,$yc)=@_; \
  $count = $count + 1; $layer=1; \
  $mappingName="annulus$count";     \
  $mappingsList .= "\n$mappingName";     \
  $commands = \
  "rotate/scale/shift \n" . \
  "  transform which mapping? \n" . \
  "  Annulus \n" . \
  "  shift \n" . \
  "    $xc $yc\n" . \
  "  mappingName \n" . \
  "  $mappingName \n" . \
  "  exit \n"; \
}
# ===================================================
#   Make an array of cylinders
#     makeDiskArray(radius,nCylx,nCyly,x0,dx0,y0,dy0)
#     
# Make cylinders at centers
#      (x0+i*dx0,y0+j*dy0)  i=0,..,nx0, j=0,..,ny0
# 
# Result: $commands
# =====================================================
sub makeDiskArray \
{ local($nCylx,$x0,$dx0,$y0)=@_; \
  local $cmds; $cmds=""; \
  for( $i=0; $i<$nCylx; $i++ ){ \
    makeDisk($x0+$i*$dx0,$y0 ); \
    $cmds = $cmds . $commands; \
  }\
  $commands=$cmds; \
}
#
# 
$deltaX=($xb-$xa)/$nCylx;
$x0=$xa + $deltaX*.5; $y0=.5*($yal+$ybl);
makeDiskArray($nCylx,$x0,$deltaX,$y0);
#
$commands
# open graphics
#
#----------------------------
# #    
#   $innerRadius=0.05; 
#   $nr = intmg(5 + $ng);
#   $deltaRadius=($nr-3)*$ds;
#   $xc1=0.; $yc1=-.25;
#   annulus 
#     mappingName 
#       lowerAnnulus1
#     $outerRadius=$innerRadius+$deltaRadius;
#     inner and outer radii 
#       $innerRadius $outerRadius
#     #
#      center: $xc1, $yc1
#      $nTheta= intmg((2.*$pi*$outerRadius)/$ds+1.5 );
#     lines 
#       $nx=$nTheta; 
#       $ny=intmg( ($deltaRadius)/$ds+2.5 );
#       $nx $ny
#     boundary conditions 
#       -1 -1 5 0 
#     share
#       # material interfaces are marked by share>=100
#       0 0 0 0 
#     exit 
#   $xc1=-2./3.; $yc1=-.25;
#   annulus 
#     mappingName 
#       lowerAnnulus2
#     $outerRadius=$innerRadius+$deltaRadius;
#     inner and outer radii 
#       $innerRadius $outerRadius
#     #
#      center: $xc1, $yc1
#      $nTheta= intmg((2.*$pi*$outerRadius)/$ds+1.5 );
#     lines 
#       $nx=$nTheta; 
#       $ny=intmg( ($deltaRadius)/$ds+2.5 );
#       $nx $ny
#     boundary conditions 
#       -1 -1 5 0 
#     share
#       # material interfaces are marked by share>=100
#       0 0 0 0 
#     exit  
#   $xc1=-1./3.; $yc1=-.25;
#   annulus 
#     mappingName 
#       lowerAnnulus3
#     $outerRadius=$innerRadius+$deltaRadius;
#     inner and outer radii 
#       $innerRadius $outerRadius
#     #
#      center: $xc1, $yc1
#      $nTheta= intmg((2.*$pi*$outerRadius)/$ds+1.5 );
#     lines 
#       $nx=$nTheta; 
#       $ny=intmg( ($deltaRadius)/$ds+2.5 );
#       $nx $ny
#     boundary conditions 
#       -1 -1 5 0 
#     share
#       # material interfaces are marked by share>=100
#       0 0 0 0 
#     exit   
#   $xc1=1./3.; $yc1=-.25;
#   annulus 
#     mappingName 
#       lowerAnnulus4
#     $outerRadius=$innerRadius+$deltaRadius;
#     inner and outer radii 
#       $innerRadius $outerRadius
#     #
#      center: $xc1, $yc1
#      $nTheta= intmg((2.*$pi*$outerRadius)/$ds+1.5 );
#     lines 
#       $nx=$nTheta; 
#       $ny=intmg( ($deltaRadius)/$ds+2.5 );
#       $nx $ny
#     boundary conditions 
#       -1 -1 5 0 
#     share
#       # material interfaces are marked by share>=100
#       0 0 0 0 
#     exit   
#   $xc1=2./3.; $yc1=-.25;
#   annulus 
#     mappingName 
#       lowerAnnulus5
#     $outerRadius=$innerRadius+$deltaRadius;
#     inner and outer radii 
#       $innerRadius $outerRadius
#     #
#      center: $xc1, $yc1
#      $nTheta= intmg((2.*$pi*$outerRadius)/$ds+1.5 );
#     lines 
#       $nx=$nTheta; 
#       $ny=intmg( ($deltaRadius)/$ds+2.5 );
#       $nx $ny
#     boundary conditions 
#       -1 -1 5 0 
#     share
#       # material interfaces are marked by share>=100
#       0 0 0 0 
#     exit                    
#
  exit this menu 
#
generate an overlapping grid 
  lowerGrid
  $mappingsList
  upperGrid
  done 
#
  change parameters 
 # define the domains -- these will behave like independent overlapping grids
    specify a domain
      # domain name:
      lowerDomain 
        # grids in the domain:
        lowerGrid
        $mappingsList
      done
    specify a domain
      # domain name:
      upperDomain 
        # grids in the domain:
        upperGrid
      done
    ghost points 
      all 
      $ng $ng $ng $ng $ng $ng
    order of accuracy
     $orderOfAccuracy
    interpolation type
      $interpType
    exit 
    # open graphics
    compute overlap
# pause
  exit
save a grid
  $name
  twoFluids
exit
