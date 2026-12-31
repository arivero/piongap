// Production replay only. The registered sampler and its campaign stay unchanged.
#define main december_campaign_main
#include "curvature.cpp"
#undef main

int main(int argc, char **argv) {
    try {
        require(argc == 5, "usage: regenerate ROOT TAG RESULTS/completion.txt STOP_UNIX");
        fs::path root = fs::absolute(argv[1]);
        string name = argv[2];
        const time_t deadline = stoll(argv[4]);
        for (auto sig : {SIGTERM, SIGHUP, SIGINT, SIGPIPE}) signal(sig, interrupt);
        require(setpriority(PRIO_PROCESS,0,max(14,getpriority(PRIO_PROCESS,0)))==0,"nice");
        auto cpus = physicalCores();
        require(cpus.size() >= 4, "four separate physical cores needed");
        auto g = find_if(begin(geometries), end(geometries),
                         [&](const Geo &a){ return a.tag() == name; });
        require(g != end(geometries), "unknown tag");
        Geo selected = *g;
        ifstream input(argv[3]);
        string line;
        int found = 0;
        while (getline(input, line)) {
            istringstream row(line);
            string key, tag, status;
            if (!(row >> key >> tag) || key != "selection" || tag != name) continue;
            int stageId, burn, records;
            require(bool(row >> status >> stageId >> selected.beta >> selected.h >> burn >> records),
                    "malformed selection");
            require(status=="accepted" && stageId==1 && burn==g->burn && records==g->records &&
                    selected.beta>0 && selected.h>0, "selection mismatch");
            ++found;
        }
        require(found==1, "need one frozen selection");
        require(!pauseRequested(root,deadline), "replay period ended or paused");
        fs::create_directories(root);
        int lock = open((root/(name+".lock")).c_str(), O_CREAT|O_RDWR,0600);
        require(lock>=0 && flock(lock,LOCK_EX|LOCK_NB)==0, "concurrent replay of this tag");
        int rc = batch(root,selected,0,cpus,deadline);
        if (!rc) measured(root/"production"/name,selected,0);
        return rc;
    } catch (const exception &e) {
        cerr << e.what() << '\n';
        return 1;
    }
}
