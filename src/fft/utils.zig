//! 常用工具函数
pub fn isPowerOfTwo(n: usize) bool {
    return n > 0 and (n & (n - 1)) == 0;
}

pub fn isPowerOfFour(n: usize) bool {
    if (!isPowerOfTwo(n)) return false;
    const mask: usize = if (@sizeOf(usize) == 8) 0x5555555555555555 else 0x55555555;
    return (n & mask) != 0;
}

pub fn nextPowerOfTwo(n: usize) usize {
    if (isPowerOfTwo(n)) return n;
    var power: usize = 1;
    while (power < n) power <<= 1;
    return power;
}

/// 通用 bit/digit 反转排列，支持任意基数（如 2、4）。
pub fn bitReversePermuteGeneric(comptime T: type, data: []T, radix: usize) void {
    const n = data.len;
    if (n <= 1) return;
    for (0..n) |i| {
        var j: usize = 0;
        var temp_i = i;
        var temp_n = n;
        while (temp_n > 1) {
            j = j * radix + (temp_i % radix);
            temp_i /= radix;
            temp_n /= radix;
        }
        if (i < j) {
            const temp = data[i];
            data[i] = data[j];
            data[j] = temp;
        }
    }
}

const std = @import("std");
const expect = std.testing.expect;

test "Utility functions" {
    try expect(isPowerOfTwo(128));
    try expect(!isPowerOfTwo(100));
    try expect(isPowerOfFour(16));
    try expect(!isPowerOfFour(12));
    try expect(nextPowerOfTwo(9) == 16);
    try expect(nextPowerOfTwo(16) == 16);
}
