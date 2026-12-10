#**************************************************************************
#
#  A grid for an interface calculation between two boxes
#   NOTE: this grid is curvilinear by default, set -rectangular=1 to over-ride this
#
# Usage: 
#         ogen [noplot] twoBoxesInterface [options]
# where options are
#     -factor=<num>      : use this factor for all directions (if given)
#     -xFactor=<num>     : default grid spacing in x-direction is multiplied by this factor
#     -yFactor=<num>     : default grid spacing in y-direction is multiplied by this factor
#     -zFactor=<num>     : default grid spacing in z-direction is multiplied by this factor
#     -xFactorScale      : scalee grid spacing by this factro in x-direction (e.g. to make finer)
#     -order=[2/4/6/8]  : order of accuracy 
#     -interp=[e/i]     : implicit or explicit interpolation
#     -bc=[d|p]
#     -rectangular=[0|1] : 1 = build a rectangular grid
#     -dir=[0|1|2]       : the interface is normal to the x (0, default), y (1) or z (2) direction.
#                          For dir=1,2 the name gets a "Y" or "Z" after the prefix and the boxes are permuted
#                          so that [xa,xb] is the extent in the interface-normal direction.
# Examples:
#    ogen -noplot twoBoxesInterface -xFactor=1 -order=2 -interp=e    (creates twoBoxesInterfacee111.order2.hdf)
#    ogen -noplot twoBoxesInterface -factor=1 -order=2 -interp=e
#    ogen -noplot twoBoxesInterface -factor=2 -order=2 -interp=e
#    ogen -noplot twoBoxesInterface -factor=4 -order=2 -interp=e
#    ogen -noplot twoBoxesInterface -factor=8 -order=2 -interp=e
# 
#    ogen -noplot twoBoxesInterface -order=4 -interp=e -factor=1
#    ogen -noplot twoBoxesInterface -order=4 -interp=e -factor=2
#    ogen -noplot twoBoxesInterface -order=4 -interp=e -factor=4
#    ogen -noplot twoBoxesInterface -order=4 -interp=e -factor=8
#    ogen -noplot twoBoxesInterface -order=4 -interp=e -factor=16
# -- periodic
#    ogen -noplot twoBoxesInterface -order=4 -interp=e -bc=p -factor=2
# -- rotated:
#    ogen -noplot twoBoxesInterface -factor=1 -order=2 -angle=45 -name="twoBoxesInterfaceRotated1.order2.hdf" 
#    ogen -noplot twoBoxesInterface -factor=1 -order=4 -angle=45 -name="twoBoxesInterfaceRotated1.order4.hdf"
# -- interface normal to y or z (creates twoBoxesInterfaceYe1.order2.hdf, twoBoxesInterfaceZe1.order2.hdf):
#    ogen -noplot twoBoxesInterface -rectangular=1 -dir=1 -factor=1 -order=2 -interp=e
#    ogen -noplot twoBoxesInterface -rectangular=1 -dir=2 -factor=1 -order=2 -interp=e
#
#**************************************************************************
$prefix="twoBoxesInterface"; $name=""; 
$order=2; $bc="d"; $rectangular=0; 
$factor=-1; $xFactor=1; $yFactor=1; $zFactor=1; 
$xFactorScale=1.; # scale number of grid lines in x by this factor
$interp="i"; $interpType = "implicit for all grids";
$angle=0;  $rotAxis=1;   # rotation axis 0, 1, or 2 
$angle2=0; $rotaAxis2=2; # optional second rotation
#
# $bcLeft = "1 100  1  1  1 1"; 
# $bcRight= "100 1  1  1  1 1"; 
# 
$bclp = "1 100 -1 -1  -1 -1 ";  # periodic in the y/z-direction
$bcrp= "100 1 -1 -1  -1 -1 ";  # periodic in the y/z-direction
# 
$xa=-1;    $xb=1.; 
$ya= 0.;   $yb=.5; 
$za= 0.;   $zb=.5; 
$numGhost=-1;  # if this value is set, then use this number of ghost points
$dir=0;        # interface is normal to this direction (0,1,2)
#
# 
# get command line arguments
GetOptions("order=i"=>\$order,"factor=i"=> \$factor,"xFactor=i"=> \$xFactor,"yFactor=i"=> \$yFactor,"zFactor=i"=> \$zFactor,\
           "interp=s"=> \$interp,"rectangular=i"=> \$rectangular,\
           "name=s"=>\$name,"bc=s"=>\$bc,"numGhost=i"=>\$numGhost,"prefix=s"=>\$prefix,"xFactorScale=f"=>\$xFactorScale,\
	         "angle=f"=> \$angle,"rotAxis=i"=> \$rotAxis,"angle2=f"=> \$angle2,"rotAxis2=i"=> \$rotAxis2,\
           "xa=f"=> \$xa,"xb=f"=> \$xb,"dir=i"=> \$dir );
if( $dir eq 1 ){ $prefix .= "Y"; }elsif( $dir eq 2 ){ $prefix .= "Z"; }
# 
if( $factor>0 ){ $xFactor=$factor; $yFactor=$factor; $zFactor=$factor; }
if( $order eq 2 ){ $orderOfAccuracy="second order"; $ng=2; }\
elsif( $order eq 4 ){ $orderOfAccuracy="fourth order"; $ng=2; }\
elsif( $order eq 6 ){ $orderOfAccuracy="sixth order"; $ng=4; }\
elsif( $order eq 8 ){ $orderOfAccuracy="eighth order"; $ng=6; }
# 
if( $interp eq "e" ){ $interpType = "explicit for all grids"; }
# 
$suffix = ".order$order"; 
if( $bc eq "p" ){ $suffix .= "p"; } # periodic
if( $numGhost ne -1 ){ $ng = $numGhost; } # overide number of ghost
if( $numGhost ne -1 ){ $suffix .= ".ng$numGhost"; } 
if( $factor>0 && $name eq "" ){ $name = $prefix . "$interp$factor" . $suffix . ".hdf"; }
if( $name eq "" ){ $name = $prefix . "$interp$xFactor$yFactor$zFactor" . $suffix . ".hdf"; }
# printf("name=[$name]\n"); 
if( $bc eq "p" ){ $bcLeft=$bclp; $bcRight=$bcrp; }
#
# --- Corners, BCs and share flags for an interface normal to direction $dir ---
#   [xa,xb] is the extent in the interface-normal direction, [ya,yb] and [za,zb] the tangential extents.
#   For dir=0 this reproduces the original grid.
@lo=($xa,$ya,$za); @hi=($xb,$yb,$zb);
if( $dir ne 0 ){ ($lo[0],$lo[$dir])=($lo[$dir],$lo[0]); ($hi[0],$hi[$dir])=($hi[$dir],$hi[0]); }
@loL=@lo; @hiL=@hi; $hiL[$dir]=0.;   # left box
@loR=@lo; @hiR=@hi; $loR[$dir]=0.;   # right box
$bcTan = 1; if( $bc eq "p" ){ $bcTan=-1; }  # bc on tangential faces
@bcL=($bcTan,$bcTan,$bcTan,$bcTan,$bcTan,$bcTan); $bcL[2*$dir]=1; $bcL[2*$dir+1]=100;
@bcR=($bcTan,$bcTan,$bcTan,$bcTan,$bcTan,$bcTan); $bcR[2*$dir]=100; $bcR[2*$dir+1]=1;
$bcLeft = join(" ",@bcL); $bcRight = join(" ",@bcR);
@shL=(0,0,0,0,0,0); $shL[2*$dir+1]=100; $shareLeft = join(" ",@shL);
@shR=(0,0,0,0,0,0); $shR[2*$dir]=100;   $shareRight= join(" ",@shR);
# center of rotation: on the interface, in the middle of the tangential directions
@rc=( ($lo[0]+$hi[0])*.5, ($lo[1]+$hi[1])*.5, ($lo[2]+$hi[2])*.5 ); $rc[$dir]=0.;
$xr=$rc[0]; $yr=$rc[1]; $zr=$rc[2];
#
# 
#
#
if( $interp eq "e" ){ $interpType = "explicit for all grids"; }
#
#
#**************************************************************************
#
#
# domain parameters:  
$dsx= $xFactorScale*(.1/$xFactor);       # target grid spacing in the x direction
$dsy= .1/$yFactor;                       # target grid spacing in the y direction
$dsz= .1/$zFactor;                       # target grid spacing in the y direction
#
create mappings
#
#  here is the left grid
#
  Box
    set corners
     $loL[0] $hiL[0] $loL[1] $hiL[1] $loL[2] $hiL[2]
    lines
      $nx=int( ($hiL[0]-$loL[0])/$dsx+1.5 );
      $ny=int( ($hiL[1]-$loL[1])/$dsy+1.5 );
      $nz=int( ($hiL[2]-$loL[2])/$dsz+1.5 );
      $nx $ny $nz
    boundary conditions
      $bcLeft
    share
 # for now interfaces are marked with share>=100
      $shareLeft
    mappingName
      if( $rectangular ){ $leftBox0 = "leftBox"; $leftBox="leftBoxRotated"; }else{ $leftBox0 = "leftBox0"; $leftBox="leftBox"; }
      $leftBox0
  exit
#
#
  Box
    set corners
     $loR[0] $hiR[0] $loR[1] $hiR[1] $loR[2] $hiR[2]
    lines
      $nx=int( ($hiR[0]-$loR[0])/$dsx+1.5 );
      $ny=int( ($hiR[1]-$loR[1])/$dsy+1.5 );
      $nz=int( ($hiR[2]-$loR[2])/$dsz+1.5 );
      $nx $ny $nz
    boundary conditions
      $bcRight
    share
 # for now interfaces are marked with share>=100
      $shareRight
    mappingName
      if( $rectangular ){ $rightBox0 = "rightBox"; $rightBox="rightBoxRotated"; }else{ $rightBox0 = "rightBox0"; $rightBox="rightBox"; }
      $rightBox0
  exit
#
#
  rotate/scale/shift
    transform which mapping?
      $leftBox0
    rotate
     # rotate about the x, y, or z-axis
     $angle $rotAxis
     $xr $yr $zr
    # optionally rotate a second time
    if( $angle2 ne 0 ){ $rotateCommand ="rotate\n $angle2 $rotAxis2\n  $xr $yr $zr"; }else{ $rotateCommand="#"; }
    $rotateCommand
    # pause
    mappingName
      $leftBox
    exit
#
  rotate/scale/shift
    transform which mapping?
      $rightBox0
    rotate
     $angle $rotAxis
     $xr $yr $zr
    # rotate a second time
   $rotateCommand
    mappingName
      $rightBox
    exit
#
  exit this menu
#
generate an overlapping grid
  leftBox
  rightBox
  done 
  change parameters
 # define the domains -- these will behave like independent overlapping grids
    specify a domain
 # domain name:
      leftDomain 
 # grids in the domain:
      leftBox
      done
    specify a domain
 # domain name:
      rightDomain 
 # grids in the domain:
      rightBox
      done
    order of accuracy
     $orderOfAccuracy
 # choose implicit or explicit interpolation
    interpolation type
      $interpType
    ghost points
      all
      $ng $ng $ng $ng $ng $ng 
  exit
# pause
  compute overlap
# pause
  exit
#
save an overlapping grid
  $name
  twoBoxesInterface
exit
