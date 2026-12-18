#include "GL_GraphicsInterface.h"


#include "mogl.h"

#ifdef NO_APP
using GUITypes::real;
#endif


void display(const int & win_number);

void init(const int & win_number);


int GL_GraphicsInterface::
offScreenRender(const char * fileName,
                GraphicsParameters & parameters /* =Overture::defaultGraphicsParameters() */ )
// ===============================================================================================
// /Description:
//    Render off screen in a buffer.
// /resolution (input) : resolution of the buffer max(width,height)=resolution. If resolution<=0 then
//    the maximum available resolution is chosen.
// ===============================================================================================
{
  int returnValue=0;

  // First try a framebuffer object in the current context (works with modern OpenGL drivers)
  returnValue=offScreenRenderFBO(fileName,parameters);
  if( returnValue==1 )
    returnValue=offScreenRenderMesa(fileName,parameters);  // old Mesa (OSMesa) rendering
#ifdef OV_USE_X11
  if( returnValue==1 )
  {
    returnValue=offScreenRenderX(fileName,parameters);
  }
#endif
  if( returnValue==1 )
  {
    printf("ERROR:uanble to perform off-screen rendering for the hardCopy command\n"
           "      neither FBO, OSMesa or X-pixmap rendering seems to be available\n"
           "      Try choosing the `frame buffer' rendering option\n");
  }

  return returnValue;
}


// ================================================================================================
//   Off-screen rendering using an OpenGL framebuffer object (FBO)
//
// The plot is rendered into an FBO that is created in the *current* (on-screen) context so that
// all the display lists of the window are available. This requires OpenGL 3.0 or the extension
// GL_ARB_framebuffer_object or GL_EXT_framebuffer_object (available with the legacy OpenGL 2.1
// context on macOS/XQuartz, Mesa and NVIDIA/AMD drivers).
// ================================================================================================

#ifdef OV_USE_X11
#include <GL/glx.h>
#endif

#include <map>

// Constants for framebuffer objects, in case the GL headers are too old to define them (e.g. Mesa 7.x).
// The values are fixed by the OpenGL specification and are the same for the core and EXT versions.
#ifndef GL_FRAMEBUFFER
#define GL_FRAMEBUFFER                0x8D40
#endif
#ifndef GL_RENDERBUFFER
#define GL_RENDERBUFFER               0x8D41
#endif
#ifndef GL_COLOR_ATTACHMENT0
#define GL_COLOR_ATTACHMENT0          0x8CE0
#endif
#ifndef GL_DEPTH_ATTACHMENT
#define GL_DEPTH_ATTACHMENT           0x8D00
#endif
#ifndef GL_FRAMEBUFFER_COMPLETE
#define GL_FRAMEBUFFER_COMPLETE       0x8CD5
#endif
#ifndef GL_FRAMEBUFFER_BINDING
#define GL_FRAMEBUFFER_BINDING        0x8CA6
#endif
#ifndef GL_RENDERBUFFER_BINDING
#define GL_RENDERBUFFER_BINDING       0x8CA7
#endif
#ifndef GL_MAX_RENDERBUFFER_SIZE
#define GL_MAX_RENDERBUFFER_SIZE      0x84E8
#endif
#ifndef GL_DEPTH_COMPONENT24
#define GL_DEPTH_COMPONENT24          0x81A6
#endif
#ifndef GL_ALIASED_LINE_WIDTH_RANGE
#define GL_ALIASED_LINE_WIDTH_RANGE   0x846E
#endif

// ================================================================================================
//   Line widths and point sizes that can be scaled at render time
//
// glLineWidth/glPointSize values are fixed when a display list is compiled, so changing the
// "line width scale factor" only affects things plotted afterwards. To be able to scale the
// widths when an existing plot is rendered at high resolution, ovLineWidth/ovPointSize record,
// when compiling a display list:
//      glLineWidth(width);       // the usual value (used if the width list below is empty)
//      glCallList(widthList);    // a small list that holds glLineWidth(width*scale)
// A nested glCallList is resolved when the outer list is executed, so redefining the width lists
// (ovSetLineWidthRenderScale) changes the widths of all existing plots.
//
// The width lists use display list numbers far above those used by GL_GraphicsInterface (which
// numbers its lists starting from 1). Each graphics window has its own OpenGL context and
// therefore its own set of width lists.
// ================================================================================================
namespace
{
const GLuint widthListBase=2000000000u;

typedef std::map<GLfloat,GLuint> WidthListMap;

struct WindowWidthLists
{
  WindowWidthLists() : nextList(widthListBase), scale(1.f) {}
  WidthListMap lineLists, pointLists;
  GLuint nextList;
  GLfloat scale;
};

std::map<int,WindowWidthLists> windowWidthLists;

void
setWidth( const bool isLine, const GLfloat width )
{
  WindowWidthLists & wl = windowWidthLists[moglGetCurrentWindow()];

  GLint listIndex=0;
  glGetIntegerv(GL_LIST_INDEX,&listIndex);  // non-zero if we are compiling a display list
  if( listIndex==0 )
  {
    // not compiling a display list: set the (scaled) width now
    if( isLine ) glLineWidth(width*wl.scale); else glPointSize(width*wl.scale);
    return;
  }

  // compiling a display list
  if( isLine ) glLineWidth(width); else glPointSize(width);

  WidthListMap & lists = isLine ? wl.lineLists : wl.pointLists;
  WidthListMap::iterator it=lists.find(width);
  GLuint widthList;
  if( it==lists.end() )
  {
    // New width: reserve a list number. The list is defined in ovSetLineWidthRenderScale (we cannot
    // call glNewList while compiling another list); until then it is empty and the width above is used.
    widthList=wl.nextList++;
    lists[width]=widthList;
  }
  else
    widthList=it->second;

  glCallList(widthList);
}

void
defineWidthLists( const WidthListMap & lists, const bool isLine, const GLfloat scale )
{
  for( WidthListMap::const_iterator it=lists.begin(); it!=lists.end(); ++it )
  {
    glNewList(it->second,GL_COMPILE);
    // call the functions directly, (glLineWidth) avoids the glPassThrough macros in GL_GraphicsInterface.h
    if( isLine ) (glLineWidth)(it->first*scale); else (glPointSize)(it->first*scale);
    glEndList();
  }
}
}  // end anonymous namespace

void
ovLineWidth(float width)
{
  setWidth(true,width);
}

void
ovPointSize(float size)
{
  setWidth(false,size);
}

void
ovSetLineWidthRenderScale(float scale)
// =========================================================================================
// /Description:
//    Scale all line widths and point sizes (set with ovLineWidth/ovPointSize) in the display
//    lists of the current graphics window by `scale'. Use scale=1 to restore the normal widths.
//    This must not be called while a display list is being compiled.
// =========================================================================================
{
  WindowWidthLists & wl = windowWidthLists[moglGetCurrentWindow()];
  wl.scale=scale;
  defineWidthLists(wl.lineLists, true, scale);
  defineWidthLists(wl.pointLists,false,scale);
}

float
ovGetLineWidthRenderScale()
{
  return windowWidthLists[moglGetCurrentWindow()].scale;
}


namespace
{
// Function pointers for the FBO functions (the core and EXT versions have the same signatures)
// Our own types for the FBO function pointers, so that this file compiles with old GL headers
// (e.g. Mesa 7.x) whose glext.h predates OpenGL 3.0. The core and EXT versions have the same signatures.
#ifndef APIENTRY
#define APIENTRY
#endif
typedef void   (APIENTRY *ovGenFramebuffersProc)(GLsizei n, GLuint *framebuffers);
typedef void   (APIENTRY *ovDeleteFramebuffersProc)(GLsizei n, const GLuint *framebuffers);
typedef void   (APIENTRY *ovBindFramebufferProc)(GLenum target, GLuint framebuffer);
typedef GLenum (APIENTRY *ovCheckFramebufferStatusProc)(GLenum target);
typedef void   (APIENTRY *ovGenRenderbuffersProc)(GLsizei n, GLuint *renderbuffers);
typedef void   (APIENTRY *ovDeleteRenderbuffersProc)(GLsizei n, const GLuint *renderbuffers);
typedef void   (APIENTRY *ovBindRenderbufferProc)(GLenum target, GLuint renderbuffer);
typedef void   (APIENTRY *ovRenderbufferStorageProc)(GLenum target, GLenum internalformat, GLsizei width, GLsizei height);
typedef void   (APIENTRY *ovFramebufferRenderbufferProc)(GLenum target, GLenum attachment, GLenum renderbuffertarget, GLuint renderbuffer);

struct FBOFunctions
{
  bool initialized, available;
  ovGenFramebuffersProc         genFramebuffers;
  ovDeleteFramebuffersProc      deleteFramebuffers;
  ovBindFramebufferProc         bindFramebuffer;
  ovCheckFramebufferStatusProc  checkFramebufferStatus;
  ovGenRenderbuffersProc        genRenderbuffers;
  ovDeleteRenderbuffersProc     deleteRenderbuffers;
  ovBindRenderbufferProc        bindRenderbuffer;
  ovRenderbufferStorageProc     renderbufferStorage;
  ovFramebufferRenderbufferProc framebufferRenderbuffer;
};

FBOFunctions fbo = { false, false };

void *
getGLProcAddress( const char *name )
{
#ifdef OV_USE_X11
  // glXGetProcAddress is standard in GLX 1.4; the declaration of glXGetProcAddressARB in glx.h
  // is skipped by some headers (e.g. if glxext.h was included first)
  #ifdef GLX_VERSION_1_4
    return (void*)glXGetProcAddress( (const GLubyte*)name );
  #else
    return (void*)glXGetProcAddressARB( (const GLubyte*)name );
  #endif
#else
  return NULL;
#endif
}

bool
hasExtension( const char *extensions, const char *name )
// check for the exact name in the space separated list of extensions
{
  if( extensions==NULL ) return false;
  const size_t len=strlen(name);
  for( const char *p=strstr(extensions,name); p!=NULL; p=strstr(p+len,name) )
  {
    if( (p==extensions || p[-1]==' ') && (p[len]==' ' || p[len]=='\0') )
      return true;
  }
  return false;
}

// Look up the FBO functions. This must be called with a current GL context.
bool
initFBOFunctions()
{
  if( fbo.initialized )
    return fbo.available;
  fbo.initialized=true;
  fbo.available=false;

  const char *version   =(const char*)glGetString(GL_VERSION);
  const char *extensions=(const char*)glGetString(GL_EXTENSIONS);
  if( version==NULL )
    return false;  // no current context

  int major=0;
  sscanf(version,"%d",&major);

  // Use the core names for GL>=3.0 or ARB_framebuffer_object, otherwise the EXT names
  const char *suffix=NULL;
  if( major>=3 || hasExtension(extensions,"GL_ARB_framebuffer_object") )
    suffix="";
  else if( hasExtension(extensions,"GL_EXT_framebuffer_object") )
    suffix="EXT";
  else
  {
    printf("offScreenRenderFBO: framebuffer objects are not supported (GL_VERSION=%s)\n",version);
    return false;
  }

  char name[80];
  #define OV_GET_FBO_FUNCTION(member,type,base) \
    snprintf(name,sizeof(name),"%s%s",base,suffix); \
    fbo.member=(type)getGLProcAddress(name);        \
    if( fbo.member==NULL ) { printf("offScreenRenderFBO: unable to find %s\n",name); return false; }

  OV_GET_FBO_FUNCTION(genFramebuffers,        ovGenFramebuffersProc,        "glGenFramebuffers");
  OV_GET_FBO_FUNCTION(deleteFramebuffers,     ovDeleteFramebuffersProc,     "glDeleteFramebuffers");
  OV_GET_FBO_FUNCTION(bindFramebuffer,        ovBindFramebufferProc,        "glBindFramebuffer");
  OV_GET_FBO_FUNCTION(checkFramebufferStatus, ovCheckFramebufferStatusProc, "glCheckFramebufferStatus");
  OV_GET_FBO_FUNCTION(genRenderbuffers,       ovGenRenderbuffersProc,       "glGenRenderbuffers");
  OV_GET_FBO_FUNCTION(deleteRenderbuffers,    ovDeleteRenderbuffersProc,    "glDeleteRenderbuffers");
  OV_GET_FBO_FUNCTION(bindRenderbuffer,       ovBindRenderbufferProc,       "glBindRenderbuffer");
  OV_GET_FBO_FUNCTION(renderbufferStorage,    ovRenderbufferStorageProc,    "glRenderbufferStorage");
  OV_GET_FBO_FUNCTION(framebufferRenderbuffer,ovFramebufferRenderbufferProc,"glFramebufferRenderbuffer");
  #undef OV_GET_FBO_FUNCTION

  fbo.available=true;
  return true;
}
}  // end anonymous namespace


int GL_GraphicsInterface::
offScreenRenderFBO(const char * fileName,
                   GraphicsParameters & parameters /* =Overture::defaultGraphicsParameters() */ )
// ===============================================================================================
// /Description:
//    Render off screen into a framebuffer object in the current context and save the
//    result in a file.
// /Return value: 0=success, 1=FBO rendering is not available (the caller should try another method).
//    Set the environment variable OVERTURE_NO_FBO to turn off this method.
// ===============================================================================================
{
  if( getenv("OVERTURE_NO_FBO")!=NULL )
    return 1;

  if( !initFBOFunctions() )
    return 1;

  const real time=getCPU();

  GLint params[4];
  glGetIntegerv(GL_VIEWPORT,params);
  const GLint oldViewport[4]={params[0],params[1],params[2],params[3]};

  GLint maxViewport[2], maxRenderbufferSize=0;
  glGetIntegerv(GL_MAX_VIEWPORT_DIMS,maxViewport);
  glGetIntegerv(GL_MAX_RENDERBUFFER_SIZE,&maxRenderbufferSize);

  int resolution= parameters.isDefault() || parameters.rasterResolution<=0 ?
    rasterResolution[currentWindow] : parameters.rasterResolution;

  int horizontalResolution= parameters.isDefault() || parameters.rasterResolution<=0 ?
    horizontalRasterResolution[currentWindow] : parameters.rasterResolution;

  const int width  = min(horizontalResolution, min(maxViewport[0],maxRenderbufferSize));
  const int height = min(resolution,           min(maxViewport[1],maxRenderbufferSize));
  if( width<horizontalResolution || height<resolution )
    printf("offScreenRenderFBO:WARNING: requested raster size %i x %i reduced to the maximum %i x %i\n",
           horizontalResolution,resolution,width,height);
  if( width<=0 || height<=0 )
    return 1;

  // save state that is changed below
  GLint oldFramebuffer=0, oldRenderbuffer=0, oldDrawBuffer=GL_BACK, oldReadBuffer=GL_BACK;
  glGetIntegerv(GL_FRAMEBUFFER_BINDING,&oldFramebuffer);
  glGetIntegerv(GL_RENDERBUFFER_BINDING,&oldRenderbuffer);
  glGetIntegerv(GL_DRAW_BUFFER,&oldDrawBuffer);
  glGetIntegerv(GL_READ_BUFFER,&oldReadBuffer);

  while( glGetError()!=GL_NO_ERROR ) {}  // clear any old errors

  // --- create the FBO with a colour and a depth+stencil buffer ---
  GLuint frameBuffer=0, renderBuffers[2]={0,0};
  fbo.genFramebuffers(1,&frameBuffer);
  fbo.bindFramebuffer(GL_FRAMEBUFFER,frameBuffer);
  fbo.genRenderbuffers(2,renderBuffers);

  fbo.bindRenderbuffer(GL_RENDERBUFFER,renderBuffers[0]);
  fbo.renderbufferStorage(GL_RENDERBUFFER,GL_RGBA8,width,height);
  fbo.framebufferRenderbuffer(GL_FRAMEBUFFER,GL_COLOR_ATTACHMENT0,GL_RENDERBUFFER,renderBuffers[0]);

  fbo.bindRenderbuffer(GL_RENDERBUFFER,renderBuffers[1]);
  fbo.renderbufferStorage(GL_RENDERBUFFER,GL_DEPTH_COMPONENT24,width,height);
  fbo.framebufferRenderbuffer(GL_FRAMEBUFFER,GL_DEPTH_ATTACHMENT,GL_RENDERBUFFER,renderBuffers[1]);

  const GLenum status=fbo.checkFramebufferStatus(GL_FRAMEBUFFER);
  int returnValue=0;
  if( status!=GL_FRAMEBUFFER_COMPLETE )
  {
    printf("offScreenRenderFBO: framebuffer is not complete (status=0x%x, size=%i x %i)\n",
           (unsigned int)status,width,height);
    returnValue=1;
  }
  else
  {
    glDrawBuffer(GL_COLOR_ATTACHMENT0);
    glReadBuffer(GL_COLOR_ATTACHMENT0);

    // Scale line widths and point sizes with the raster size, relative to the default off-screen
    // resolution of 1024 x 1024 (scale=1 at 1024, 2 at 2048, 0.5 at 512). The smaller side is used
    // since the plot keeps its aspect ratio and so its size is limited by the smaller side.
    // The scaling does not depend on the size of the graphics window. For backward compatibility
    // this is only done if the user has not changed the "line width scale factor".
    const real defaultRasterResolution=1024.;  // default for rasterResolution and horizontalRasterResolution
    real widthScale=1.;
    if( lineWidthScaleFactor[currentWindow]==1. )
    {
      widthScale=min(width,height)/defaultRasterResolution;
      if( widthScale!=1. )
      {
        GLfloat lineRange[2]={1.,1.};
        glGetFloatv(GL_ALIASED_LINE_WIDTH_RANGE,lineRange);
        printf(" offScreenRenderFBO: scaling line widths and point sizes by %4.2f (raster %i x %i relative to %g x %g,"
               " max line width=%g)\n"
               "   (set the `line width scale factor' to turn off this automatic scaling)\n",
               widthScale,width,height,defaultRasterResolution,defaultRasterResolution,lineRange[1]);
        ovSetLineWidthRenderScale(widthScale);
      }
    }

    glViewport(0,0,width,height);
    init(currentWindow);     // updates leftSide, rightSide, top and bottom and the projection matrix
    display(currentWindow);  // renders all display lists of this window
    glFinish();

    if( widthScale!=1. )
      ovSetLineWidthRenderScale(1.);  // restore the normal widths

    unsigned char *buffer = new unsigned char [width*height*4];
    glPixelStorei(GL_PACK_ALIGNMENT,1);
    glReadPixels(0,0,width,height,GL_RGBA,GL_UNSIGNED_BYTE,buffer);

    const GLenum err=glGetError();
    if( err!=GL_NO_ERROR )
      printf("offScreenRenderFBO:WARNING: OpenGL error 0x%x during off-screen rendering\n",(unsigned int)err);

    int rgbType=1;  // buffer holds (r,g,b,a) unsigned bytes
    saveRasterInAFile(fileName,buffer,width,height,rgbType,parameters);
    delete [] buffer;
  }

  // --- restore the on-screen frame buffer and the viewing transformations ---
  fbo.bindFramebuffer(GL_FRAMEBUFFER,oldFramebuffer);
  fbo.bindRenderbuffer(GL_RENDERBUFFER,oldRenderbuffer);
  fbo.deleteRenderbuffers(2,renderBuffers);
  fbo.deleteFramebuffers(1,&frameBuffer);
  glDrawBuffer(oldDrawBuffer);
  glReadBuffer(oldReadBuffer);
  glViewport(oldViewport[0],oldViewport[1],oldViewport[2],oldViewport[3]);
  init(currentWindow);

  if( returnValue==0 )
    printf(" offScreenRenderFBO: image was rendered, raster size=%i by %i, cpu=%5.1f (s)\n",
           width,height,getCPU()-time);

  return returnValue;
}


#ifdef OV_USE_X11

#include <GL/glx.h> 
int
moglGetInfo( Display *&dpy_, XVisualInfo *&vi, GLXContext & cx );

int GL_GraphicsInterface::
offScreenRenderX(const char * fileName,
                GraphicsParameters & parameters /* =Overture::defaultGraphicsParameters() */ )
// ===============================================================================================
// /Description:
//    Render off screen in a buffer. This version uses an X pixmap to render into. It may not work
//    if the glx server is using direct rendering.
// /resolution (input) : resolution of the buffer max(width,height)=resolution. If resolution<=0 then
//    the maximum available resolution is chosen.
// ===============================================================================================
{
  int oldCurrent = moglGetCurrentWindow();
  GLint params[8];

  // printf("INFO: The hardCopy function only works in the active window.\n");

  // get the size of the current window, so we can reset once we are done.
  glGetIntegerv(GL_VIEWPORT,params);
  const int width = params[2], height=params[3];
  
  // printf("osRenderX: Current viewPort: width = %i, height = %i \n",width,height);
   

  glGetIntegerv(GL_MAX_VIEWPORT_DIMS,params);
  GLint width2 = params[0], height2=params[1];
  // printf("Largest possible viewPort: width = %i, height = %i \n",width2,height2);

  int resolution= parameters.isDefault() || parameters.rasterResolution<=0 ? 
    rasterResolution[currentWindow] : parameters.rasterResolution;

  int horizontalResolution= parameters.isDefault() || parameters.rasterResolution<=0 ? 
    horizontalRasterResolution[currentWindow] : parameters.rasterResolution;
  
  resolution = min(resolution, params[1]);
  horizontalResolution = min(horizontalResolution, params[0]);

  width2 = horizontalResolution;
  height2 = resolution;

  Display *dpy;
  XVisualInfo *vi;
  GLXContext cxMogl;
  Pixmap pmap;
  GLXPixmap glxpmap;
  int imageWidth = width2, imageHeight = height2;

// get the display, visual and glxcontext from mogl
  moglGetInfo( dpy,vi,cxMogl );

  if( glXIsDirect(dpy, cxMogl) )
  {
    printf("offScreenRender:WARNING: OpenGL is using DIRECT rendering to the hardware. It may not be\n"
           "   possible to render off screen. If this message is followed by an X error then you should\n"
           "   choose the hardcopy rendering option `frame buffer' instead of `off screen' \n");
  }
//    printf("offScreenRender: render image, context is %s \n", 
//  	 (glXIsDirect(dpy, cxMogl))? "DIRECT": "NOT DIRECT");

//    //make a context - no direct rendering
//    GLXContext cx = glXCreateContext(dpy, vi, /* display list sharing */ cxMogl,
//  			/* No direct */ GL_FALSE);

//    int configuration[] =  { GLX_DOUBLEBUFFER, GLX_RGBA, GLX_DEPTH_SIZE, 16, GLX_RED_SIZE, 1, GLX_GREEN_SIZE, 1,
//                             GLX_BLUE_SIZE, 1, None   };
     
//    vi = glXChooseVisual(dpy,DefaultScreen(dpy), &configuration[1]);
//    if( vi==NULL )
//    {
//      vi = glXChooseVisual(dpy,DefaultScreen(dpy), &configuration[0]);
//      if( vi==NULL )
//      {
//        printf("offScreenRender:ERROR choosing a visual\n");
//        throw "error";
//      }
//    }
  
  if (dpy == NULL)
    printf("could not open display \n");

  if (!glXQueryExtension(dpy, NULL, NULL))
    printf("X server has no OpenGL GLX extension\n");

  pmap = XCreatePixmap(dpy, RootWindow(dpy, vi->screen), imageWidth, imageHeight, vi->depth);
  glxpmap = glXCreateGLXPixmap(dpy, vi, pmap);

  // printf("Render off screen, width = %i, height = %i \n",width2,height2);

// ***  glXMakeCurrent(dpy, glxpmap, cxMogl);
  glXMakeCurrent(dpy, glxpmap, cxMogl);

// set the drawing for single buffering
  glDrawBuffer(GL_FRONT);


  glViewport(0, 0, width2,height2); 
  init(currentWindow); // updates leftSide, rightSide, top and bottom. Also updates the projection matrix
  display(currentWindow); 
  glFinish();
  // printf("offScreenRender: save Raster...\n");

//   GLvoid *pixels;

//   int inColor=1; // get colours
//   pixels = grabPixels(inColor, width, height);

  float *xBuffer = new float [width2*height2*3+1000];
  for( int n=0; n<width2*height2*3+1000; n++ )
    xBuffer[n]=0.;
  
  GLint x=0,y=0;  
  glReadBuffer(GL_FRONT);
  glReadPixels( x,y,width2,height2,GL_RGB,GL_FLOAT,xBuffer);  // read the frame buffer
  glReadBuffer(GL_BACK);


  int rgbType=0;
  saveRasterInAFile(fileName,xBuffer,width2,height2,rgbType,parameters);

  // kkc 080428 moved the moglMakeContext to before glXDestroyGLXPixmap to prevent a seg fault
// reset the screen and the viewing transformations
  moglMakeCurrent(oldCurrent); // AP: This call seems pretty redundant!
  glViewport(0, 0, width,height); 
  init(currentWindow);

// cleanup
  delete [] xBuffer;
  glXDestroyGLXPixmap(dpy, glxpmap);
  XFreePixmap(dpy, pmap);
  
  // printf("offScreenRender:all done\n");

// reset the drawing for double buffering
  glDrawBuffer(GL_BACK);
  
  return 0;
}

#endif
// end ifdef OV_USE_X11


// 050128  kkc adjusted so that we can use the NVIDIA drivers with Mesa GLwM widgets (common on linux)
#if !defined(OV_USE_MESA) || OV_USE_MESA==2

int GL_GraphicsInterface::
offScreenRenderMesa(const char * fileName,
		    GraphicsParameters & parameters /* =Overture::defaultGraphicsParameters() */ )
{
  // printf("offScreenRenderMesa: Sorry, Mesa off-screen rendering is not available\n.");
  return 1;  // Mesa OS rendering is not available.
}


#else

// ******************** use this version with Mesa off-screen rendering ********************************


#include "GL/osmesa.h"
extern "C"
{
// Mesa 4.0.3 used:  #include "GL/../../src/context.h"
// For Mesa 6.2.1 :
#include "GL/../../src/mesa/main/context.h" 
}


// *********************************************************************************************
// *** This is taken from Mesa-xxx/src/OSmesa/osmesa.c  ******

/*
 * This is the OS/Mesa context struct.
 * Notice how it includes a GLcontext.  By doing this we're mimicking
 * C++ inheritance/derivation.
 * Later, we can cast a GLcontext pointer into an OSMesaContext pointer
 * or vice versa.
 */
struct osmesa_context {
   GLcontext gl_ctx;		/* The core GL/Mesa context */
   GLvisual *gl_visual;		/* Describes the buffers */
   GLframebuffer *gl_buffer;	/* Depth, stencil, accum, etc buffers */
   GLenum format;		/* either GL_RGBA or GL_COLOR_INDEX */
   void *buffer;		/* the image buffer */
   GLint width, height;		/* size of image buffer */
   GLint rowlength;		/* number of pixels per row */
   GLint userRowLength;		/* user-specified number of pixels per row */
   GLint rshift, gshift;	/* bit shifts for RGBA formats */
   GLint bshift, ashift;
   GLint rInd, gInd, bInd, aInd;/* index offsets for RGBA formats */
   GLchan *rowaddr[MAX_HEIGHT];	/* address of first pixel in each image row */
   GLboolean yup;		/* TRUE  -> Y increases upward */
				/* FALSE -> Y increases downward */
};
// ***********************************************************************************

static OSMesaContext ctx2=NULL;

int GL_GraphicsInterface::
offScreenRenderMesa(const char * fileName,
                GraphicsParameters & parameters /* =Overture::defaultGraphicsParameters() */ )
// ===============================================================================================
// /Description:
//    Render off screen in a buffer.
// /resolution (input) : resolution of the buffer max(width,height)=resolution. If resolution<=0 then
//    the maximum available resolution is chosen.
//
// /Notes: We have to play some games here to use Mesa off-screen rendering. We cannot follow
//   the example in the Mesa/demos/osdemo.c  since the Overture display(..) 
//  function does not generate the display lists, rather they are associated with
//  the current context. Therefore must associate the display lists of the current context
//  with the the OSMesa off-screen context. This requires that we use some non-public parts
//  of Mesa: we include context.h and the struct above.

{
  const real time=getCPU();

  GLint params[8];
  glGetIntegerv(GL_VIEWPORT,params);
  int width = params[2], height=params[3];

  int debug=0;

  if( false )
  {
    printf("\nNOTE: Currently, this function only works in the active window.\n"
	   "To make a window active, use the figure command\n\n");
  }
  
  if( debug >0 ) printf("Current viewPort: width = %i, height = %i \n",width,height);
   

  glGetIntegerv(GL_MAX_VIEWPORT_DIMS,params);
  GLint width2 = params[0], height2=params[1];
  // printf("Largest possible viewPort: width = %i, height = %i \n",width2,height2);

  int resolution= parameters.isDefault() || parameters.rasterResolution<=0 ? 
    rasterResolution[currentWindow] : parameters.rasterResolution;

  int horizontalResolution= parameters.isDefault() || parameters.rasterResolution<=0 ? 
    horizontalRasterResolution[currentWindow] : parameters.rasterResolution;
  
  resolution = min(resolution, params[1]);
  horizontalResolution = min(horizontalResolution, params[0]);

  width2 = horizontalResolution;
  height2 = resolution;
  
  GLcontext *CC = (GLcontext *)OSMesaGetCurrentContext(); // get the current context
  
  // *wdh* 040814 To get around a memory leak -- only allocate ctx2 once 
  // *wdh* 040814 OSMesaContext ctx, ctx2;  // *wdh* 040814
  OSMesaContext ctx;

   /* Create an RGBA-mode context */

   // We want to share the display lists of the current context (CC) with the OSMesa context ctx.
   // To do this first create another OSMesa context, ctx2, and substitute the current 
   // context into this OSMesaContext
  if( ctx2==NULL )  // *wdh* 040814
    ctx2 = OSMesaCreateContext( GL_RGBA, NULL );

  GLcontext *oldCC = (GLcontext*)(&ctx2->gl_ctx);
  ctx2->gl_ctx=* (GLcontext*)CC;  // substitute the current context into this OSMesaContext

  // create an OSMesa context and share display lists with the current context (in ctx2)
  ctx = OSMesaCreateContext( GL_RGBA, ctx2 );  

  // copy over some of the attributes: it didn't work to copy all attributes // GL_ALL_ATTRIB_BITS );
  // see Mesa/src/context.c for the next function:
//   gl_copy_context( &CC, ctx->gl_ctx, GL_LIGHTING_BIT | GL_TEXTURE_BIT ); 
  _mesa_copy_context( CC, (GLcontext*)(&ctx->gl_ctx), (GL_ALL_ATTRIB_BITS & ! GL_TRANSFORM_BIT) ); // ?? maybe

//                                   GL_LIGHTING_BIT 
//    	                            | GL_TEXTURE_BIT );
//                                  | GL_TRANSFORM_BIT   // trouble with one of these
//                                  | GL_VIEWPORT_BIT); 

  /* Allocate the image buffer */
  void *buffer;
  buffer = malloc( width2 * height2 * 4 );

   /* Bind the buffer to the context and make it current */
  OSMesaMakeCurrent( ctx, buffer, GL_UNSIGNED_BYTE, width2, height2 );

  if( debug >0 ) printf("offScreenRender: render image \n");
  if( debug >0 ) printf("Render with  width = %i, height = %i \n",width2,height2);

  glViewport(0, 0, width2,height2); 
  init(currentWindow);
  display(currentWindow); 
  glFinish();
  if( debug >0 ) printf("offScreenRender: save Raster...\n");

  int rgbType=1;
  saveRasterInAFile(fileName,buffer,width2,height2,rgbType,parameters);

  if( debug >0 ) printf("offScreenRender:all done\n");


  // reset the context to CC 
//  moglResetContext(); AP: This is done by the calling routine

  /* free the image buffer */
  free( buffer );

  /* destroy the context */
  OSMesaDestroyContext( ctx ); // *** is this ok ??
  ctx2->gl_ctx=*((GLcontext*)oldCC);
// **  OSMesaDestroyContext( ctx2 ); // *** is this ok ?? *wdh* 020705 : this is not ok with latest Mesa. Do we leak?

  printf(" offScreenRender: image was rendered, raster size=%i by %i, cpu=%5.1f (s)\n",width2,height2,getCPU()-time);

  return 0;
}

#endif // OV_USE_MESA


/* ----
void
rleCompress2( const int num, int *xBuffer, FILE *outFile, const int numPerLine )
//  Save 2 bytes from the buffer
{

  // printf("\n\n\n ***** rleCompress ****** n\n\n");

  int r;         // repetition count
  // int rb=1;  // bytes saved 
  int rb = 2;

  int maxR=128/rb;  // largest repetition count allowed is 128/rb

  int i=0;           // current char
  int count=0;       // number of chars printed on current lline
  while( i<num )
  {
    // count the number of similar chars
    r=1;
    while( r<maxR && i+r<num && xBuffer[i+r]==xBuffer[i] )
    {
      r++;
    }
    if( r>1 )
    {
      // printf("repeat: r=%i, char=%2.2X \n",r,xBuffer[i]);
      fPrintF(outFile,"%2.2X",257-r*rb);   // length = 257-r*rb
      fPrintF(outFile,"%4.4X",xBuffer[i]);
      i+=r;
      count+=1+rb;
    }
    else
    { // : b[i+1]!=b[i]
      // count number of dis-similiar chars
      r=1;
      while( r<maxR && i+r+1 < num && xBuffer[i+r+1]!=xBuffer[i+r] )
      {
	r++;
      }
      // printf("dis-similar: r=%i, start-1=%2.2X start=%2.2X , end=%2.2X, end+1=%2.2X \n",r,xBuffer[i-1],
      //       xBuffer[i],xBuffer[i+r-1],xBuffer[i+r]);
      fPrintF(outFile,"%2.2X",r*rb-1);   // length = r-1  [0,127]
      for( int j=i; j<i+r; j++ )
      {
	fPrintF(outFile,"%4.4X",xBuffer[j]);
        count+=rb;
	if( count > numPerLine )
	{
	  fPrintF(outFile,"\n");
	  count=0;
	}
      }
      i+=r;
    }
    if( count > numPerLine )
    {
      fPrintF(outFile,"\n");
      count=0;
    }
  }
  // write EOD    
  fPrintF(outFile,"%2.2X",128);

  // add some zeroes to the end of the data -- needed by printer for some reason
  for( ;count<=numPerLine; count++ )  
    fPrintF(outFile,"%2.2X",0);        
  fPrintF(outFile,"\n");
  for( i=0; i<2; i++ )
  {
    for( count=0; count<numPerLine; count++ ) 
      fPrintF(outFile,"%2.2X",0);        
    fPrintF(outFile,"\n");
  }
}
---- */




int 
getLineFromFile( FILE *file, char s[], int lim);

//\begin{>>GL_GraphicsInterfaceInclude.tex}{\subsection{psToRaster}} 
int GL_GraphicsInterface::
psToRaster(const aString & fileName,
           const aString & ppmFileName )
//----------------------------------------------------------------------
// /Description:
// Convert a RLE compressed .ps file from PlotStuff into a ppm raster 
//  /Author: WDH
//\end{GL_GraphicsInterfaceInclude.tex} 
//----------------------------------------------------------------------
{

  FILE *file;
  file=fopen(fileName.c_str(),"r" );

  char buff[180];
  aString line;

  bool done=FALSE;
  int numberOfCharsRead=1;
  while( !done && numberOfCharsRead>0  )
  {
    numberOfCharsRead=getLineFromFile(file,buff,sizeof(buff));
    line=buff;
#ifndef NO_APP
    if( line(0,18)=="[/Indexed/DeviceRGB" )
#else
    if( line.substr(0,19)=="[/Indexed/DeviceRGB" )
#endif
    {
      // printf("colour table found...\n");
      done=TRUE;
    }
  }
  if( !done )
  {
    printf("ERROR reading the file %s, this is probably not a plotStuff generated ps file in compressed RLE format\n",
	   (const char *)fileName.c_str());
    return 1;
  }
  
  const int ctSize=256;
  short ct[ctSize][3];

  int i,r,g,b;
  fgetc(file); // ">"
  // ch=fgetc(file); // ">"
  //  printf(" first char = %c\n",ch);
  for( i=0; i<ctSize; i++ )
  {
    fscanf(file,"%2X%2X%2X",&r,&g,&b);
    ct[i][0]=r; ct[i][1]=g; ct[i][2]=b;
    // printf(" ct[%i]=(%2.2X,%2.2X,%2.2X) \n",i,ct[i][0],ct[i][1],ct[i][2]);
  }
  
  int width,height;
  done=FALSE;
  numberOfCharsRead=1;
  while( !done   )
  {
    numberOfCharsRead=getLineFromFile(file,buff,sizeof(buff));
    line=buff;
#ifndef NO_APP
    if( line(0,5)=="/Width" )
#else
    if( line.substr(0,6)=="/Width" )
#endif
    {
      sScanF(line,"/Width %i",&width);
      // printf("width=%i\n",width);
      numberOfCharsRead=getLineFromFile(file,buff,sizeof(buff));
      sscanf(buff,"/Height %i",&height);
      // printf("height=%i\n",height);
      done=TRUE;
    }
  }

  done=FALSE;
  numberOfCharsRead=1;
  while( !done && numberOfCharsRead>0  )
  {
    numberOfCharsRead=getLineFromFile(file,buff,sizeof(buff));
    line=buff;
#ifndef NO_APP
    if( line(0,4)=="image" )
#else
    if( line.substr(0,5)=="image" )
#endif
    {
      // printf("image found...\n");
      done=TRUE;
    }
  }
  // Now read in the RLE compressed data and uncompress it.
  int count,index;
  done=FALSE;
  int j;
  i=0;

  GLubyte *ubuff = new GLubyte[width*height*4+1000];  // save (r,g,b,a); a is not used
  for(;;)
  {
    fscanf(file,"%2X",&count);
    if( count==128 )
      break;         // this marks EOF
    if( count>128 && count<257)
    {
      count=257-count;
      // we have a run of "count" similar characters
      fscanf(file,"%2X",&index);
      assert( index<ctSize );
      // printf("i=%i, (count,index)=(%i,%i)\n",i,count,index);
      // repeat count
      r=ct[index][0];
      g=ct[index][1];
      b=ct[index][2];
      for( j=0; j<count; j++ )
      {
	ubuff[i++]=r;
	ubuff[i++]=g;
	ubuff[i++]=b;
	i++;
      }
    }
    else 
    {
      // there are "count" dis-similar characters
      count++;
      for( j=0; j<count; j++ )
      {
        fscanf(file,"%2X",&index);
        // printf("i=%i, (count,index)*=(%i,%i)\n",i,count,index);
        assert( index<ctSize );
	ubuff[i++]=ct[index][0];
	ubuff[i++]=ct[index][1];
	ubuff[i++]=ct[index][2];
	i++;
      }
    }
    if( i>width*height*4 )
      break;
  }
  // printf(" Number of colours read =%i \n",i);
  
  // Now save this raster as a ppm file
  GraphicsParameters::HardCopyType oldHardCopyType=hardCopyType[currentWindow];
  hardCopyType[currentWindow]=GraphicsParameters::ppm;

  saveRasterInAFile(ppmFileName,ubuff,width,height,1);
  
  hardCopyType[currentWindow]=oldHardCopyType;

  delete [] ubuff;
  return 0;
}

