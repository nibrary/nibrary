#include "helpers.h"

using namespace NIBR;

TEST_SUITE_BEGIN("multithreader");

TEST_CASE("every task runs exactly once")
{
    for (int threads : {1, 2, 7}) {
        for (std::size_t range : {0, 1, 5, 1000}) {
            INFO("threads: ", threads, ", range: ", range);
            std::vector<std::atomic<int>> count(range);
            std::atomic<int> wrongThread{0};
            MT::MTRUN(range, threads, [&](const MT::TASK& task)->void {
                count[task.no]++;
                if (task.threadId >= threads) wrongThread++;
            });
            int wrongCount = 0;
            for (auto& c : count) if (c != 1) wrongCount++;
            CHECK(wrongCount  == 0);
            CHECK(wrongThread == 0);
        }
    }
}

TEST_CASE("every task runs exactly once when the progress is displayed")
{
    const auto verbose = VERBOSE();
    VERBOSE() = VERBOSE_INFO;
    std::atomic<int> count{0};
    for (int i = 0; i < 5; i++) // It should also finish each time
        MT::MTRUN(50, 4, "Testing", [&]()->void { count++; });
    VERBOSE() = verbose;
    CHECK(count == 250);
}

TEST_CASE("MTRUN stops after enough tasks are successful")
{
    for (int threads : {1, 4}) {
        INFO("threads: ", threads);
        std::atomic<int> success{0};
        std::atomic<int> total{0};
        MT::MTRUN(100000, threads, [&](const MT::TASK& task)->bool {
            total++;
            if (task.no % 2 == 0) { success++; return true; }
            return false;
        }, 10);
        CHECK(success >= 10);
        CHECK(success <= 10 + threads); // Other threads can finish the task that they have already started
        CHECK(total   <  100000);
    }
}

TEST_CASE("all tasks run if not enough of them are successful")
{
    std::atomic<int> total{0};
    MT::MTRUN(500, 4, [&]()->bool { total++; return false; }, 10);
    CHECK(total == 500);
}

TEST_CASE("createTaskRange covers all the tasks without overlaps")
{
    for (int tasks : {1, 7, 8, 100}) {
        for (int workers : {1, 3, 8}) {
            INFO("tasks: ", tasks, ", workers: ", workers);
            std::vector<int> count(tasks, 0);
            for (auto [beg, end] : MT::createTaskRange(tasks, workers))
                for (int i = beg; i <= end; i++) {
                    REQUIRE(i >= 0);
                    REQUIRE(i < tasks);
                    count[i]++;
                }
            CHECK(count == std::vector<int>(tasks, 1));
        }
    }
}

TEST_CASE("threads wait for each other at a barrier")
{
    std::atomic<int> arrived{0};
    std::atomic<int> early{0};
    MT::MTRUN(4, 4, [&](const MT::TASK&, MT::Barrier& barrier)->void {
        arrived++;
        barrier.arrive_and_wait();
        if (arrived != 4) early++;
    });
    CHECK(early == 0);
}

TEST_CASE("number of threads can't exceed the maximum")
{
    const int max = MT::MAXNUMBEROFTHREADS();
    MT::SETMAXNUMBEROFTHREADS(max + 100);
    CHECK(MT::MAXNUMBEROFTHREADS() == max);
    MT::SETMAXNUMBEROFTHREADS(0);
    CHECK(MT::MAXNUMBEROFTHREADS() == max);
}

TEST_CASE("memory: running threads")
{
    checkNoLeak([]() { MT::MTRUN(20, 4, [](const MT::TASK&)->void {}); });
}

TEST_SUITE_END();
