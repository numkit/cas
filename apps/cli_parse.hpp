// apps/cli_parse.hpp — local throwing parseExpr adapter for standalone CLI and corpus runner.
#pragma once

#include <keel/core.h>
#include <keel/exception.h>
#include <keel/string.h>
#include <stem/cas/core/parser.h>

namespace nkcli {

class ParseError : public keel::Exception {
public:
    ParseError(keel::usize pos, keel::StringRef msg)
        : keel::Exception(msg, keel::Error{keel::ErrorCode::InvalidData, 0}), pos_(pos)
    {
    }
    [[nodiscard]] keel::usize pos() const noexcept { return pos_; }

private:
    keel::usize pos_;
};

[[nodiscard]] inline stem::cas::Expr parseExpr(stem::cas::Ctx &c, keel::StringRef src)
{
    auto res = stem::cas::parse_expr(c, src);
    if (!res.is_ok()) {
        throw ParseError(res.error().offset, res.error().message.as_ref());
    }
    return *res;
}

} // namespace nkcli
