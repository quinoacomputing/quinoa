// Controller for the library

#include "M2MTransfer.hpp"
#include "TransferDetails.hpp"

#include <algorithm>
#include <cassert>

namespace exam2m {

#if defined(__clang__)
  #pragma clang diagnostic push
  #pragma clang diagnostic ignored "-Wmissing-prototypes"
  #pragma clang diagnostic ignored "-Wmissing-variable-declarations"
#endif

/* readonly */ CProxy_M2MTransfer m2mtransferProxy;

void collisionHandler( [[maybe_unused]] void *param,
                        int nColl,
                        Collision *colls )
{
  m2mtransferProxy.ckLocalBranch()->distributeCollisions( nColl, colls );
}

#if defined(__clang__)
  #pragma clang diagnostic pop
#endif

#if defined(__clang__)
  #pragma clang diagnostic push
  #pragma clang diagnostic ignored "-Wzero-as-null-pointer-constant"
  #pragma clang diagnostic ignored "-Wunused-private-field"
  #pragma clang diagnostic ignored "-Wvla"
  #pragma clang diagnostic ignored "-Wvla-extension"
#endif

void initializeCollision( const MeshBounds& bounds, std::size_t nelem,
                          CkCallback cb ) {
  const CkVector3d lower( bounds[0], bounds[2], bounds[4] );
  const CkVector3d upper( bounds[1], bounds[3], bounds[5] );
  m2mtransferProxy[0].initializeCollision( lower, upper, nelem, cb );
}

void reinitializeCollisionClient() {
  m2mtransferProxy.ckLocalBranch()->reinitializeCollisionClient();
}

void addMesh(CkArrayID p, int elem, CkCallback cb) {
  m2mtransferProxy[0].addMesh(p, elem, cb);
}

void setSourceTets(CkArrayID p, int index, std::vector< std::size_t >* inpoel, tk::UnsMesh::Coords* coords, const tk::Fields& u) {
  m2mtransferProxy.ckLocalBranch()->setSourceTets(p, index, inpoel, coords, u);
}

void setDestPoints(CkArrayID p, int index, tk::UnsMesh::Coords* coords, tk::Fields& u, CkCallback cb) {
  m2mtransferProxy.ckLocalBranch()->setDestPoints(p, index, coords, u, cb);
}

LibMain::LibMain(CkArgMsg* msg) {
  //std::cout << "LibMain() called..." << std::endl;
  delete msg;
  m2mtransferProxy = CProxy_M2MTransfer::ckNew();
  //std::cout << "LibMain() cmplt." << std::endl;
}


M2MTransfer::M2MTransfer() :
  m_collisionInitialized( false ),
  current_chunk( 0 )
{}

void M2MTransfer::initializeCollision(
  CkVector3d lower,
  CkVector3d upper,
  std::size_t nelem,
  CkCallback cb )
// *****************************************************************************
//  Create a collision grid from the background-mesh bounds and size
//! \param[in] lower Lower coordinate bounds of the background mesh
//! \param[in] upper Upper coordinate bounds of the background mesh
//! \param[in] nelem Number of elements in the background mesh
//! \param[in] cb Callback invoked after all group branches install the handle
// *****************************************************************************
{
  if (m_collisionInitialized)
    CkAbort("Collision detection has already been initialized\n");

  const MeshBounds bounds {{
    lower.x, upper.x, lower.y, upper.y, lower.z, upper.z }};
  const auto target = std::max< std::size_t >( 1, nelem / elemPerVoxel );
  const auto size = voxelSize( bounds, target );
  const CollideGrid3d gridMap(
    lower, CkVector3d(size[0], size[1], size[2]) );
  const auto collideHandle = CollideCreate(
    gridMap, CollideSerialClient(collisionHandler, 0) );

  m2mtransferProxy.setCollisionHandle( collideHandle, cb );
}

void M2MTransfer::setCollisionHandle(
  CollideHandle collideHandle,
  CkCallback cb )
// *****************************************************************************
//  Install the collision handle on this group branch
//! \param[in] collideHandle Collision-detection library instance
//! \param[in] cb Callback invoked after all group branches install the handle
// *****************************************************************************
{
  if (m_collisionInitialized)
    CkAbort("Collision detection has already been initialized\n");

  m_collideHandle = collideHandle;
  m_collisionInitialized = true;
  contribute( cb );
}

void M2MTransfer::reinitializeCollisionClient()
// *****************************************************************************
//  Restore the process-local collidecharm callback after restart
// *****************************************************************************
{
  if (!m_collisionInitialized)
    CkAbort("Cannot restore an uninitialized collision client\n");

  CollideSerialClientRestart(m_collideHandle, collisionHandler, 0);
}

void M2MTransfer::addMesh(CkArrayID p, int elem, CkCallback cb)
// *****************************************************************************
//  Register mesh with the mesh-to-mesh transfer library
//! \param[in] p Proxy from which this function call originated
//! \param[in] elem Total number of chares in the application
//! \param[in] cb Callback to inform application that the library is ready
//! \details This function registers a mesh with M2MTransfer. This needs to
//!   be called during normal execution and when restarting from checkpoint.
// *****************************************************************************
{
  if (!m_collisionInitialized)
    CkAbort("Cannot register a mesh before collision initialization\n");

  auto id = static_cast<std::size_t>(CkGroupID(p).idx);
  if (proxyMap.count(id) == 0) {
    CkArrayOptions opts;
    opts.bindTo(p);
    opts.setNumInitial(elem);
    MeshData mesh;
    mesh.m_nchare = elem;
    mesh.m_firstchunk = current_chunk;
    mesh.m_collideHandle = m_collideHandle;
    mesh.m_proxy = CProxy_TransferDetails::ckNew(p, mesh, cb, opts);
    proxyMap[id] = mesh;
    current_chunk += elem;
    //std::cout << "M2MTransfer::addMesh() cmplt. " << thisIndex << std::endl;
  } else {
    CkAbort("Uhoh...\n");
  }
}
void M2MTransfer::setMesh( CkArrayID p, MeshData d ) {
  proxyMap[static_cast<std::size_t>(CkGroupID(p).idx)] = d;
}

void M2MTransfer::setDestPoints(CkArrayID p, int index, tk::UnsMesh::Coords* coords, tk::Fields& u, CkCallback cb) {
  m_destmesh = static_cast<std::size_t>(CkGroupID(p).idx);
  TransferDetails* w = proxyMap[m_destmesh].m_proxy[index].ckLocal();
  assert(w);
  w->setDestPoints(coords, u, cb);
}

void M2MTransfer::setSourceTets(CkArrayID p, int index, std::vector< std::size_t >* inpoel, tk::UnsMesh::Coords* coords, const tk::Fields& u) {
  m_sourcemesh = static_cast<std::size_t>(CkGroupID(p).idx);
  TransferDetails* w = proxyMap[m_sourcemesh].m_proxy[index].ckLocal();
  assert(w);
  w->setSourceTets(inpoel, coords, u);
}

void
M2MTransfer::distributeCollisions(int nColl, Collision* colls)
// *****************************************************************************
//  Called when all potential collisions have been found, and now need to be
//  destributed to the chares in the destination mesh to determine actual
//  collisions.
//! \param[in] nColl Number of potential collisions found
//! \param[in] colls The list of potential collisions
// *****************************************************************************
{
  //CkPrintf("Collisions found: %i\n", nColl);
  auto first = static_cast<int>(proxyMap[m_destmesh].m_firstchunk);
  auto nchare = static_cast<int>(proxyMap[m_destmesh].m_nchare);
  std::vector<Collision> separated[nchare];

  // Separate collisions based on the destination mesh chare they belong to
  for (int i = 0; i < nColl; i++) {
    if (colls[i].A.chunk >= first && colls[i].A.chunk < first + nchare) {
      separated[static_cast<std::size_t>(colls[i].A.chunk - first)].push_back(colls[i]);
    } else {
      separated[static_cast<std::size_t>(colls[i].B.chunk - first)].push_back(colls[i]);
    }
  }

  // Send out each list to the destination chares for further processing
  for (int i = 0; i < nchare; i++) {
    //CkPrintf("Dest mesh chunk %i has %lu\n", i, separated[i].size());
    proxyMap[m_destmesh].m_proxy[i].processCollisions(
        proxyMap[m_sourcemesh].m_proxy,
        proxyMap[m_sourcemesh].m_nchare,
        proxyMap[m_sourcemesh].m_firstchunk,
        static_cast<int>(separated[i].size()),
        separated[i].data() );
  }
}

#if defined(__clang__)
  #pragma clang diagnostic pop
#endif

} // exam2m::

#include "NoWarning/m2mtransfer.def.h"
