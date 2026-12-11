module CliffordAlgebrasPrettyTablesExt

using CliffordAlgebras
import PrettyTables
import PrettyTables: pretty_table

struct PrettyTablesBackend <: CliffordAlgebras._TableBackend end

function __init__()
    CliffordAlgebras._TABLE_BACKEND[] = PrettyTablesBackend()
end

function CliffordAlgebras._render_table(
    ::PrettyTablesBackend,
    io::IO,
    table;
    show_row_number::Bool = false,
    crop = :none,
    show_header::Bool = false,
    alignment = :c,
    vlines = nothing,
    hlines = nothing,
)
    if pkgversion(PrettyTables) >= v"3"
        _render_v3(io, table, show_row_number, show_header, alignment, vlines, hlines)
    else
        _render_v2(io, table, show_row_number, crop, show_header, alignment, vlines, hlines)
    end
    nothing
end

function _render_v2(io, table, show_row_number, crop, show_header, alignment, vlines, hlines)
    opts = (
        show_row_number = show_row_number,
        crop = crop,
        show_header = show_header,
        alignment = alignment,
    )
    if vlines === nothing && hlines === nothing
        pretty_table(io, table; opts...)
    elseif vlines === nothing
        pretty_table(io, table; opts..., hlines = hlines)
    elseif hlines === nothing
        pretty_table(io, table; opts..., vlines = vlines)
    else
        pretty_table(io, table; opts..., vlines = vlines, hlines = hlines)
    end
end

# PrettyTables 3 always draws the outer frame and takes the inner separator positions
# (after data row/column k) through the table format.
function _render_v3(io, table, show_row_number, show_header, alignment, vlines, hlines)
    nrows, ncols = size(table)
    inner(lines, n) = [k for k in lines if 0 < k < n]
    format_kwargs = Dict{Symbol,Any}()
    hlines === nothing || (format_kwargs[:horizontal_lines_at_data_rows] = inner(hlines, nrows))
    vlines === nothing || (format_kwargs[:vertical_lines_at_data_columns] = inner(vlines, ncols))
    pretty_table(
        io,
        table;
        show_column_labels = show_header,
        show_row_number_column = show_row_number,
        alignment = alignment,
        fit_table_in_display_horizontally = false,
        fit_table_in_display_vertically = false,
        table_format = PrettyTables.TextTableFormat(; format_kwargs...),
    )
end

end # module
