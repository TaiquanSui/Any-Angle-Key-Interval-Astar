#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

#ifdef _MSC_VER
#include <intrin.h>
#endif

namespace aakia {

// Minimum-priority queue of states ordered by f; among equal f, the largest g comes first. The entries lie in buckets
// of width 1/64, and the first nonempty bucket is searched for its minimum, so extraction is exact. Entries beyond the
// window of buckets wait in an overflow list. The buckets are reused by later queries.
class BucketQueue {
public:
    struct Entry {
        double f = 0.0;
        double g = 0.0;
        int state = -1;
    };

    void clear() {
        for (int word = 0; word < WORDS; ++word) {
            while (occupied_[word] != 0) {
                buckets_[word * 64 + lowestBit(occupied_[word])].clear();
                occupied_[word] &= occupied_[word] - 1;
            }
        }
        overflow_.clear();
        started_ = false;
        size_ = 0;
        first_ = 0;
        top_ = NONE;
    }

    bool empty() const { return size_ == 0; }

    void push(const Entry& entry) {
        if (!started_) base_ = std::floor((entry.f - 4.0) * BUCKETS_PER_UNIT) / BUCKETS_PER_UNIT;
        started_ = true;
        ++size_;
        insert(entry);
    }

    // An entry of minimum priority; the queue must not be empty.
    const Entry& top() {
        if (top_ == NONE) findTop();
        return buckets_[top_][topIndex_];
    }

    void pop() {
        if (top_ == NONE) findTop();
        std::vector<Entry>& bucket = buckets_[top_];
        bucket[topIndex_] = bucket.back();
        bucket.pop_back();
        if (bucket.empty()) occupied_[top_ / 64] &= ~(std::uint64_t{1} << (top_ % 64));
        top_ = NONE;
        --size_;
    }

private:
    static constexpr int NONE = -1;
    static constexpr double BUCKETS_PER_UNIT = 64.0;
    static constexpr int WORDS = 64;
    static constexpr int BUCKETS = 64 * WORDS;

    std::vector<std::vector<Entry>> buckets_ = std::vector<std::vector<Entry>>(BUCKETS);
    std::uint64_t occupied_[WORDS] = {};  // one bit per bucket: whether it is nonempty
    std::vector<Entry> overflow_, moved_;
    bool started_ = false;  // whether an entry was pushed since the last clear()
    std::size_t size_ = 0;
    double base_ = 0.0;  // f-value at which the window starts; smaller values go to the first bucket
    int first_ = 0;      // no bucket before this one is occupied
    int top_ = NONE;     // position of the minimum, if known
    std::size_t topIndex_ = 0;

    static bool before(const Entry& a, const Entry& b) { return a.f < b.f || (a.f == b.f && a.g > b.g); }

    static int lowestBit(std::uint64_t word) {
#ifdef _MSC_VER
        unsigned long index;
        _BitScanForward64(&index, word);
        return static_cast<int>(index);
#else
        return __builtin_ctzll(word);
#endif
    }

    void insert(const Entry& entry) {
        const double position = (entry.f - base_) * BUCKETS_PER_UNIT;
        if (position >= BUCKETS) {
            overflow_.push_back(entry);
            return;
        }
        const int b = position < 0.0 ? 0 : static_cast<int>(position);
        buckets_[b].push_back(entry);
        occupied_[b / 64] |= std::uint64_t{1} << (b % 64);
        first_ = std::min(first_, b);
        if (top_ != NONE && (b < top_ || (b == top_ && before(entry, buckets_[top_][topIndex_])))) {
            top_ = b;
            topIndex_ = buckets_[b].size() - 1;
        }
    }

    // First occupied bucket from first_ on, or NONE.
    int firstOccupied() const {
        if (first_ >= BUCKETS) return NONE;
        int word = first_ / 64;
        std::uint64_t bits = occupied_[word] & (~std::uint64_t{0} << (first_ % 64));
        while (bits == 0) {
            if (++word == WORDS) return NONE;
            bits = occupied_[word];
        }
        return word * 64 + lowestBit(bits);
    }

    void findTop() {
        top_ = firstOccupied();
        if (top_ == NONE) {
            // All entries are in the overflow list: move the window to the smallest of them.
            double minimum = overflow_.front().f;
            for (const Entry& entry : overflow_) minimum = std::min(minimum, entry.f);
            base_ = std::floor(minimum * BUCKETS_PER_UNIT) / BUCKETS_PER_UNIT;
            first_ = BUCKETS;
            moved_.swap(overflow_);
            for (const Entry& entry : moved_) insert(entry);
            moved_.clear();
            top_ = firstOccupied();
        }
        first_ = top_;
        const std::vector<Entry>& bucket = buckets_[top_];
        topIndex_ = 0;
        for (std::size_t i = 1; i < bucket.size(); ++i) {
            if (before(bucket[i], bucket[topIndex_])) topIndex_ = i;
        }
    }
};

}  // namespace aakia
