# The loops over depths or frequencies that the threads of Julia share. A task takes one item at a time and has work
# arrays of its own, and each sum is filled by one task in the order of the frequencies, so that the results do not
# depend on the number of threads.

# the number of tasks for a loop over `n` items: one for each thread, and no more than there are items
recruit(n::Integer) = max(min(Threads.nthreads(), n), 1)

const BLAS_LOCK = ReentrantLock()
const BLAS_CALLERS = Ref(0)         # the loops that are running with tasks
const BLAS_THREADS = Ref(1)         # the number of threads that BLAS had before the first of them

# call f with BLAS on one thread, so that it does not compete with the tasks for the processors
function confine(f::F) where {F}
    lock(BLAS_LOCK) do
        if BLAS_CALLERS[] == 0
            BLAS_THREADS[] = BLAS.get_num_threads()
            BLAS.set_num_threads(1)
        end
        BLAS_CALLERS[] += 1
    end
    try
        f()
    finally
        lock(BLAS_LOCK) do
            BLAS_CALLERS[] -= 1
            BLAS_CALLERS[] == 0 && BLAS.set_num_threads(BLAS_THREADS[])
        end
    end
end

const GROUPS = 4            # groups of items for each task, so that a fast processor takes more of them

# 1:n in the groups of consecutive items that the tasks take, all of them in one for one thread
function share(n::Integer, workers::Integer = recruit(n))
    workers <= 1 && return [1:Int(n)]
    collect(Iterators.partition(1:Int(n), cld(n, GROUPS * workers)))
end

# wait for a task, and keep its exception for the caller
function settle(task::Task)
    try
        wait(task)
    catch
    end
    nothing
end

# Call f(i, worker) for each i in 1:n on `workers` tasks, each of which takes the next i when it has done one. `worker`
# is the number of the task, which chooses its work arrays. The first exception of a task is thrown as it is.
function spread(f::F, n::Integer, workers::Integer = recruit(n)) where {F}
    if workers <= 1
        for i in 1:n
            f(i, 1)
        end
        return nothing
    end
    next = Threads.Atomic{Int}(1)
    confine() do
        tasks = map(1:workers) do worker
            Threads.@spawn while true
                i = Threads.atomic_add!(next, 1)
                i > n && break
                f(i, worker)
            end
        end
        foreach(settle, tasks)
        failed = findfirst(istaskfailed, tasks)
        failed === nothing || throw(tasks[failed].exception)
    end
    nothing
end
