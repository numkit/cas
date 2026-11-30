// include/numkit/cas/parse_expr.hpp — throwing parseExpr adapter over keel::cas::parse_expr.
#pragma once

#include <keel/cas/core/parser.h>
#include <keel/core.h>
#include <keel/exception.h>
#include <keel/string.h>

namespace numkit::cas {

class ParseError : public keel::Exception {
public:
    ParseError(keel::usize pos, keel::StringRef msg)
        : keel::Exception(msg, keel::Error{keel::ErrorCode::InvalidData, 0}), pos_(pos)
    {
    }
    keel::usize pos() const { return pos_; }

private:
    keel::usize pos_;
};

inline keel::cas::Expr parseExpr(keel::cas::Ctx &c, keel::StringRef src)
{
    auto res = keel::cas::parse_expr(c, src);
    if (!res.is_ok()) {
        throw ParseError(res.error().offset, res.error().message.as_ref());
    }
    return *res;
}

} // namespace numkit::cas
