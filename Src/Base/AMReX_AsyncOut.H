#ifndef AMREX_ASYNCOUT_H_
#define AMREX_ASYNCOUT_H_
#include <AMReX_Config.H>

#include <functional>
#include <string>

/**
 * \file AMReX_AsyncOut.H
 * \brief Asynchronous output interface backed by a background writer thread.
 */

namespace amrex::AsyncOut {

/**
 * \struct amrex::AsyncOut::WriteInfo
 * \brief Slot assignment metadata for ranks sharing an output file.
 * \ingroup amrex_io
 */
struct WriteInfo {
    int ifile;
    int ispot;
    int nspots;
};

/**
 * \brief Initialize the asynchronous output infrastructure.
 * \ingroup amrex_io
 */
void Initialize ();
/**
 * \brief Tear down resources owned by the asynchronous output subsystem.
 * \ingroup amrex_io
 */
void Finalize ();

/**
 * \brief Query whether asynchronous output is enabled at runtime.
 * \ingroup amrex_io
 */
bool UseAsyncOut ();

/**
 * \brief Compute this rank's write slot information for multi-file output.
 * \param rank MPI rank requesting metadata.
 * \return WriteInfo describing file index, slot, and slots per file.
 * \ingroup amrex_io
 */
WriteInfo GetWriteInfo (int rank);

/**
 * \brief Submit a job functor to the asynchronous writer thread.
 * \param a_f Functor that performs the output operations.
 * \ingroup amrex_io
 */
void Submit (std::function<void()>&& a_f);
/**
 * \overload
 * \ingroup amrex_io
 */
void Submit (std::function<void()> const& a_f);

/**
 * \brief Block until all submitted asynchronous jobs have completed.
 * \ingroup amrex_io
 */
void Finish ();

/**
 * \brief Whether asynchronous writes should fsync() before reporting success.
 *
 * Controlled by ``amrex.async_out_fsync`` (default true). Writing without it
 * cannot detect a failure that is only enforced at write-back -- a quota or
 * ENOSPC condition on a delayed-allocation filesystem -- because write(2) and
 * close(2) have both already returned success by then. See fsync(2) EDQUOT.
 *
 * The cost is real: fsync blocks until the data is durable, where write-back
 * is otherwise lazy and overlapped. It runs on the writer thread, so stepping
 * is unaffected, but the drain at exit lengthens and ranks sharing a file
 * serialise behind each other.
 *
 * \ingroup amrex_io
 */
bool FsyncOnWrite ();

/**
 * \brief Record that an asynchronous write failed.
 *
 * Intended to be called from inside a submitted job, i.e. on the background
 * writer thread, where aborting directly is unsafe: amrex::Abort() from a
 * non-main thread may not produce a usable backtrace or a clean MPI_Abort.
 * The failure is logged immediately (from every rank that sees one, since the
 * failing rank need not be the I/O process) and retained so that the main
 * thread can abort at the next CheckWriteFailures() call.
 *
 * \param what Description of the failure, including the file involved.
 * \ingroup amrex_io
 */
void RecordWriteFailure (std::string const& what);

/**
 * \brief Abort if any asynchronous write has been reported as failed.
 *
 * Must be called on the main thread. Cheap when nothing has failed (one
 * relaxed atomic load), so it is safe to call on ordinary code paths. AMReX
 * calls it when submitting a new job and again after the final drain in
 * Finalize(); the latter guarantees that a failure cannot let the process
 * exit with status 0.
 *
 * \ingroup amrex_io
 */
void CheckWriteFailures ();

/**
 * \brief Called inside a submitted user job function to wait for this rank's
 *        turn to access the file.
 *
 * This is not for waiting for the job to finish; use Finish() for that.
 *
 * \ingroup amrex_io
 */
void Wait ();
/**
 * \brief Called inside a submitted user job function to notify the next rank
 *        sharing the file that it may proceed.
 * \ingroup amrex_io
 */
void Notify ();

}

#endif
